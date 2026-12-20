//! BRepLib_ValidateEdge and BRepCheck::PrecCurve / PrecSurface: the deviation between an edge's reference curve and
//! one of its curves on a surface, sampled at 23 parameters.
//!
//! Port of BRepLib_ValidateEdge.cxx (private here; it belongs with BRepLib, see docs/occt-check.md) and of
//! BRepCheck.cxx (PrecCurve, PrecSurface). Only the approximate method is ported: the exact one
//! (GeomLib_CheckCurveOnSurface) is used only when the analyzer is asked for it, and returns `NotImplemented`.

use crate::error::{Error, Result};
use crate::locate_ext_pc::LocateExtPC;
use occt_brepadaptor::{CurveAdaptor, CurveOnSurface, SurfaceAdaptor};
use occt_geom::{CurveType, SurfaceType};
use occt_gp::precision;

/// BRepCheck::PrecCurve: for an ellipse, the largest Epsilon of its centre coordinates and radii; else RealEpsilon.
pub fn prec_curve(c: &CurveAdaptor) -> Result<f64> {
    let mut a_xe_max = precision::REAL_EPSILON;
    if c.get_type() == CurveType::Ellipse {
        let el = c.ellipse()?;
        let loc = el.location();
        let mut x = [loc.x(), loc.y(), loc.z(), el.major_radius(), el.minor_radius()];
        a_xe_max = -1.;
        for xi in x.iter_mut() {
            if *xi < 0. {
                *xi = -*xi;
            }
            let xe = occt_bspl::epsilon(*xi);
            if xe > a_xe_max {
                a_xe_max = xe;
            }
        }
    }
    Ok(a_xe_max)
}

/// BRepCheck::PrecSurface: for a cone, the largest Epsilon of its apex-side location coordinates and reference radius;
/// else RealEpsilon.
pub fn prec_surface(s: &SurfaceAdaptor) -> Result<f64> {
    let mut a_xe_max = precision::REAL_EPSILON;
    if s.get_type()? == SurfaceType::Cone {
        let cone = s.cone()?;
        let loc = cone.location();
        let mut x = [loc.x(), loc.y(), loc.z(), cone.ref_radius()];
        a_xe_max = -1.;
        for xi in x.iter_mut() {
            if *xi < 0. {
                *xi = -*xi;
            }
            let xe = occt_bspl::epsilon(*xi);
            if xe > a_xe_max {
                a_xe_max = xe;
            }
        }
    }
    Ok(a_xe_max)
}

/// BRepLib_ValidateEdge
pub struct ValidateEdge<'a> {
    reference: &'a CurveAdaptor,
    other: &'a CurveOnSurface,
    same_parameter: bool,
    control_points_number: i32,
    tolerance_for_checking: f64,
    calculated_distance: f64,
    exit_if_tolerance_exceeded: bool,
    is_done: bool,
    is_exact_method: bool,
}

impl<'a> ValidateEdge<'a> {
    /// BRepLib_ValidateEdge(ReferenceCurve, OtherCurve, SameParameter): 22 control intervals.
    pub fn new(reference: &'a CurveAdaptor, other: &'a CurveOnSurface, same_parameter: bool) -> Self {
        ValidateEdge {
            reference,
            other,
            same_parameter,
            control_points_number: 22,
            tolerance_for_checking: 0.,
            calculated_distance: 0.,
            exit_if_tolerance_exceeded: false,
            is_done: false,
            is_exact_method: false,
        }
    }

    pub fn set_control_points_number(&mut self, n: i32) {
        self.control_points_number = n;
    }
    pub fn set_exact_method(&mut self, b: bool) {
        self.is_exact_method = b;
    }
    pub fn is_exact_method(&self) -> bool {
        self.is_exact_method
    }
    pub fn is_done(&self) -> bool {
        self.is_done
    }

    fn correct_tolerance(&self, tol: f64) -> Result<f64> {
        let s = self.other.get_surface().ok_or(Error::Failure("Adaptor3d_CurveOnSurface without surface"))?;
        let cp = prec_curve(self.reference)?;
        let sp = prec_surface(s)?;
        let delta = if cp > sp { cp } else { sp };
        Ok(tol + delta)
    }

    /// SetExitIfToleranceExceeded(Tol): stop sampling as soon as the deviation passes Tol + the precision.
    pub fn set_exit_if_tolerance_exceeded(&mut self, tol: f64) -> Result<()> {
        self.exit_if_tolerance_exceeded = true;
        self.tolerance_for_checking = self.correct_tolerance(tol)?;
        Ok(())
    }

    /// CheckTolerance(Tol): Tol + the precision is above the computed deviation.
    pub fn check_tolerance(&self, tol: f64) -> Result<bool> {
        Ok(self.correct_tolerance(tol)? > self.calculated_distance)
    }

    /// GetMaxDistance(): the deviation times 1.00001.
    pub fn get_max_distance(&self) -> f64 {
        self.calculated_distance * 1.00001
    }

    /// The computed deviation itself (OCCT's private myCalculatedDistance).
    pub fn calculated_distance(&self) -> f64 {
        self.calculated_distance
    }

    /// UpdateTolerance(Tol): raise Tol to the deviation times 1.00001.
    pub fn update_tolerance(&self, tol: &mut f64) {
        let c = self.calculated_distance * 1.00001;
        if c > *tol {
            *tol = c;
        }
    }

    /// Process()
    pub fn process(&mut self) -> Result<()> {
        if self.is_exact_method && self.same_parameter {
            Err(Error::NotImplemented("BRepLib_ValidateEdge: exact method (GeomLib_CheckCurveOnSurface)"))
        } else {
            self.process_approx()
        }
    }

    fn process_approx(&mut self) -> Result<()> {
        self.is_done = true;
        let sq_tol = self.tolerance_for_checking * self.tolerance_for_checking;
        let rf = self.reference.first_parameter();
        let rl = self.reference.last_parameter();
        let of = self.other.first_parameter();
        let ol = self.other.last_parameter();
        let mut max_sq = 0.;
        let n = if self.control_points_number < 1 { 1 } else { self.control_points_number };
        let is_projection = !self.same_parameter
            || (of - rf).abs() > precision::p_confusion()
            || (ol - rl).abs() > precision::p_confusion();
        if !is_projection {
            for i in 0..=n {
                let prm = ((n - i) as f64 * rf + i as f64 * rl) / n as f64;
                let rp = self.reference.value(prm)?;
                let op = self.other.value(prm)?;
                let d = rp.square_distance(&op);
                if d > max_sq {
                    max_sq = d;
                }
                if self.exit_if_tolerance_exceeded && max_sq > sq_tol {
                    self.calculated_distance = max_sq.sqrt();
                    return Ok(());
                }
            }
        } else {
            let rp = self.reference.value(rf)?;
            let op = self.other.value(of)?;
            let d = rp.square_distance(&op);
            if d > max_sq {
                max_sq = d;
            }
            if self.exit_if_tolerance_exceeded && max_sq > sq_tol {
                self.calculated_distance = max_sq.sqrt();
                return Ok(());
            }
            let rp = self.reference.value(rl)?;
            let op = self.other.value(ol)?;
            let d = rp.square_distance(&op);
            if d > max_sq {
                max_sq = d;
            }
            if self.exit_if_tolerance_exceeded && max_sq > sq_tol {
                self.calculated_distance = max_sq.sqrt();
                return Ok(());
            }
            let other_adaptor = CurveAdaptor::OnSurface(Box::new(self.other.clone()));
            let mut ref_ext = LocateExtPC::new(self.reference, rf, rl, self.reference.resolution(precision::confusion())?)?;
            let mut oth_ext =
                LocateExtPC::new(&other_adaptor, of, ol, other_adaptor.resolution(precision::confusion())?)?;
            for i in 1..n {
                let rparam = ((n - i) as f64 * rf + i as f64 * rl) / n as f64;
                let rpt = self.reference.value(rparam)?;
                let oparam = ((n - i) as f64 * of + i as f64 * ol) / n as f64;
                let opt = other_adaptor.value(oparam)?;
                ref_ext.perform(&opt, rparam)?;
                if ref_ext.is_done() {
                    if ref_ext.square_distance()? > max_sq {
                        max_sq = ref_ext.square_distance()?;
                    }
                    if self.exit_if_tolerance_exceeded && max_sq > sq_tol {
                        self.calculated_distance = max_sq.sqrt();
                        return Ok(());
                    }
                } else {
                    self.is_done = false;
                    return Ok(());
                }
                oth_ext.perform(&rpt, oparam)?;
                if oth_ext.is_done() {
                    if oth_ext.square_distance()? > max_sq {
                        max_sq = oth_ext.square_distance()?;
                    }
                    if self.exit_if_tolerance_exceeded && max_sq > sq_tol {
                        self.calculated_distance = max_sq.sqrt();
                        return Ok(());
                    }
                } else {
                    self.is_done = false;
                    return Ok(());
                }
            }
        }
        self.calculated_distance = max_sq.sqrt();
        Ok(())
    }
}
