//! Port of IntStart_SearchInside.gxx as IntPatch_TheSearchInside (TheFunction = IntPatch_TheSurfFunction,
//! ThePSurface = Adaptor3d_Surface, TheTopolTool = Adaptor3d_TopolTool): interior starting points of the
//! intersection of a parametric surface with a quadric, by Newton (math_FunctionSetRoot) from the domain's
//! sample points and 12 points near the corners.

use crate::adaptor::topol_tool::TopolTool;
use crate::adaptor::Surface;
use crate::intpatch::surf_function::SurfFunction;
use crate::intsurf::interior_point::InteriorPoint;
use crate::{Error, Result};
use occt_gp::{precision, Pnt2d, Vec2d};
use occt_math::function::FunctionSet;
use occt_math::{FunctionSetRoot, Vector};
use occt_topo::top_abs::State;

/// IntPatch_TheSearchInside
#[derive(Clone, Debug, Default)]
pub struct SearchInside {
    done: bool,
    list: Vec<InteriorPoint>,
}

fn check(func: &mut SurfFunction) -> Result<()> {
    match func.take_error() {
        Some(e) => Err(e),
        None => Ok(()),
    }
}

fn interior_point(func: &mut SurfFunction, u: f64, v: f64) -> Result<InteriorPoint> {
    let psol = *func.point();
    let d3 = func.direction_3d()?;
    let d2 = func.direction_2d()?;
    Ok(InteriorPoint::new(psol, u, v, d3, Vec2d::new(d2.x(), d2.y())))
}

impl SearchInside {
    pub fn new() -> Self {
        Self::default()
    }

    /// Perform(Func, PS, T, Epsilon)
    pub fn perform<'a>(&mut self, func: &mut SurfFunction<'a>, ps: &'a Surface, t: &mut TopolTool, epsilon: f64) -> Result<()> {
        self.done = false;
        self.list.clear();
        let mut binf = Vector::new(1, 2);
        let mut bsup = Vector::new(1, 2);
        let mut uvap = Vector::new(1, 2);
        let mut toler = Vector::new(1, 2);
        let mut umin = ps.first_u_parameter();
        let mut vmin = ps.first_v_parameter();
        let mut umax = ps.last_u_parameter();
        let mut vmax = ps.last_v_parameter();
        binf[1] = umin;
        binf[2] = vmin;
        bsup[1] = umax;
        bsup[2] = vmax;
        let nbsample_u = t.nb_samples_u()?;
        let nbsample_v = t.nb_samples_v()?;
        let nbsample = t.nb_samples()?;
        let mut du = bsup[1] - binf[1];
        let mut dv = bsup[2] - binf[2];
        du /= nbsample_u as f64 * 0.5;
        dv /= nbsample_v as f64 * 0.5;
        let toler1 = ps.u_resolution(precision::confusion())?;
        let toler2 = ps.v_resolution(precision::confusion())?;
        toler[1] = toler1;
        toler[2] = toler2;
        let mut maxtol = toler1;
        if toler2 > maxtol {
            maxtol = toler2;
        }
        maxtol *= 1000.0;
        if maxtol > du * 0.001 {
            maxtol = du * 0.001;
        }
        if maxtol > dv * 0.001 {
            maxtol = dv * 0.001;
        }
        func.set_surface(ps);
        let tol = func.tolerance();
        let mut rsnld = FunctionSetRoot::with_tolerance(&*func, &toler, 100);
        umin += du * 0.01;
        vmin += dv * 0.01;
        umax -= du * 0.01;
        vmax -= dv * 0.01;
        for i in 1..=nbsample + 12 {
            let mut nepastester = false;
            if i <= nbsample {
                let (s2d, _s3d) = t.sample_point(i)?;
                uvap[1] = s2d.x();
                uvap[2] = s2d.y();
                let u1 = umin.max(uvap[1] - du);
                let v1 = vmin.max(uvap[2] - dv);
                let u2 = umax.min(uvap[1] + du);
                let v2 = vmax.min(uvap[2] + dv);
                binf[1] = u1;
                binf[2] = v1;
                bsup[1] = u2;
                bsup[2] = v2;
                let pextrm1 = ps.value(u1, v1)?;
                let pextrm2 = ps.value(u2, v2)?;
                let mut valf = Vector::new(1, 1);
                func.value(&uvap, &mut valf);
                check(func)?;
                let rvalf = valf[1];
                let dist_pp = pextrm1.square_distance(&pextrm2);
                if rvalf * rvalf > 3.0 * dist_pp {
                    nepastester = true;
                }
            } else {
                let s2d = match i - nbsample {
                    1 | 5 => Pnt2d::new(umin + du * 0.02, vmin + dv * 0.02),
                    2 | 6 => Pnt2d::new(umax - du * 0.02, vmin + dv * 0.02),
                    3 | 7 => Pnt2d::new(umin + du * 0.02, vmax - dv * 0.02),
                    4 | 8 => Pnt2d::new(umax - du * 0.02, vmax - dv * 0.02),
                    9 => Pnt2d::new(umin + du * 0.005, vmin + dv * 0.005),
                    10 => Pnt2d::new(umax - du * 0.005, vmin + dv * 0.005),
                    11 => Pnt2d::new(umin + du * 0.005, vmax - dv * 0.005),
                    _ => Pnt2d::new(umax - du * 0.005, vmax - dv * 0.005),
                };
                uvap[1] = s2d.x();
                uvap[2] = s2d.y();
                binf[1] = umin.max(uvap[1] - du);
                binf[2] = vmin.max(uvap[2] - dv);
                bsup[1] = umax.min(uvap[1] + du);
                bsup[2] = vmax.min(uvap[2] + dv);
            }
            if nepastester {
                continue;
            }
            rsnld.perform_bounded(func, &uvap, &binf, &bsup, false);
            check(func)?;
            if !rsnld.is_done() || func.root().abs() > tol || func.is_tangent()? {
                continue;
            }
            let psol = *func.point();
            uvap = rsnld.root()?.clone();
            let mut found = false;
            for ipj in &self.list {
                let pj = ipj.value();
                if (pj.x() - psol.x()).abs() <= epsilon
                    && (pj.y() - psol.y()).abs() <= epsilon
                    && (pj.z() - psol.z()).abs() <= epsilon
                    && (uvap[1] - ipj.u_parameter()).abs() <= toler1
                    && (uvap[2] - ipj.v_parameter()).abs() <= toler2
                {
                    found = true;
                    break;
                }
            }
            if !found {
                let situ = t.classify(&Pnt2d::new(uvap[1], uvap[2]), maxtol, false);
                if situ == State::In {
                    let ip = interior_point(func, uvap[1], uvap[2])?;
                    self.list.push(ip);
                }
            }
        }
        self.done = true;
        Ok(())
    }

    /// Perform(Func, PS, UStart, VStart): one Newton search from a given point.
    pub fn perform_from<'a>(&mut self, func: &mut SurfFunction<'a>, ps: &'a Surface, ustart: f64, vstart: f64) -> Result<()> {
        self.done = false;
        self.list.clear();
        let mut binf = Vector::new(1, 2);
        let mut bsup = Vector::new(1, 2);
        let mut toler = Vector::new(1, 2);
        binf[1] = ps.first_u_parameter();
        binf[2] = ps.first_v_parameter();
        bsup[1] = ps.last_u_parameter();
        bsup[2] = ps.last_v_parameter();
        toler[1] = ps.u_resolution(precision::confusion())?;
        toler[2] = ps.v_resolution(precision::confusion())?;
        if ustart - binf[1] > -toler[1]
            && ustart - bsup[1] < toler[1]
            && vstart - binf[2] > -toler[2]
            && vstart - bsup[2] < toler[2]
        {
            func.set_surface(ps);
            let mut uvap = Vector::new(1, 2);
            uvap[1] = ustart;
            uvap[2] = vstart;
            let mut rsnld = FunctionSetRoot::with_tolerance(&*func, &toler, 100);
            rsnld.perform_bounded(func, &uvap, &binf, &bsup, false);
            check(func)?;
            if rsnld.is_done() {
                let tol = func.tolerance();
                let valf = func.root();
                if valf.abs() <= tol && !func.is_tangent()? {
                    let r = rsnld.root()?;
                    let (u, v) = (r[1], r[2]);
                    let ip = interior_point(func, u, v)?;
                    self.list.push(ip);
                }
            }
        }
        self.done = true;
        Ok(())
    }

    pub fn is_done(&self) -> bool {
        self.done
    }
    /// NbPoints: NotDone before Perform.
    pub fn nb_points(&self) -> Result<usize> {
        if !self.done {
            return Err(Error::NotDone("IntStart_SearchInside::NbPoints"));
        }
        Ok(self.list.len())
    }
    /// Value(Index), 1-based.
    pub fn value(&self, index: usize) -> Result<&InteriorPoint> {
        if !self.done {
            return Err(Error::NotDone("IntStart_SearchInside::Value"));
        }
        if index < 1 {
            return Err(Error::OutOfRange("IntStart_SearchInside::Value"));
        }
        self.list.get(index - 1).ok_or(Error::OutOfRange("IntStart_SearchInside::Value"))
    }
    pub fn points(&self) -> &[InteriorPoint] {
        &self.list
    }
}
