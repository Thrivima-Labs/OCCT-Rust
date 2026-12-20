//! Approx_ComputeCLine (ModelingData/TKGeomBase/Approx/Approx_ComputeCLine.gxx), instantiated by OCCT as
//! Approx_FitAndDivide (3D) and Approx_FitAndDivide2d (2D) on AppCont_Function: Bezier approximation of a
//! continuous multi-line with AppCont_LeastSquare, cutting the parameter interval in halves until the tolerances
//! are reached. One generic port serves both instantiations (the template code is the same).

use occt_approx::app_par_curves::{Constraint, MultiCurve};
use occt_gp::precision;

use crate::app_cont::{AppContFunction, LeastSquare};
use crate::Result;

const MAXSEGM: i32 = 1000;

/// Approx_ComputeCLine (Approx_FitAndDivide / Approx_FitAndDivide2d).
#[derive(Clone, Debug)]
pub struct ComputeCLine {
    multi_curves: Vec<MultiCurve>,
    firstparam: Vec<f64>,
    lastparam: Vec<f64>,
    the_multi_curve: MultiCurve,
    alldone: bool,
    tolreached: bool,
    tolers3d: Vec<f64>,
    tolers2d: Vec<f64>,
    degremin: i32,
    degremax: i32,
    tol3d: f64,
    tol2d: f64,
    currenttol3d: f64,
    currenttol2d: f64,
    cut: bool,
    first_c: Constraint,
    last_c: Constraint,
    max_segments: i32,
    inv_order: bool,
    hang_checking: bool,
    /// Number of AppCont_LeastSquare runs (not an OCCT accessor; the tests compare it).
    pub nb_lsq: i32,
}

impl ComputeCLine {
    /// Approx_ComputeCLine(degreemin, degreemax, Tolerance3d, Tolerance2d, cutting, FirstC, LastC): the fields only.
    pub fn new(
        degreemin: i32,
        degreemax: i32,
        tolerance3d: f64,
        tolerance2d: f64,
        cutting: bool,
        first_c: Constraint,
        last_c: Constraint,
    ) -> Self {
        ComputeCLine {
            multi_curves: Vec::new(),
            firstparam: Vec::new(),
            lastparam: Vec::new(),
            the_multi_curve: MultiCurve::default(),
            alldone: false,
            tolreached: false,
            tolers3d: Vec::new(),
            tolers2d: Vec::new(),
            degremin: degreemin,
            degremax: degreemax,
            tol3d: tolerance3d,
            tol2d: tolerance2d,
            currenttol3d: 0.0,
            currenttol2d: 0.0,
            cut: cutting,
            first_c,
            last_c,
            max_segments: MAXSEGM,
            inv_order: true,
            hang_checking: true,
            nb_lsq: 0,
        }
    }

    /// Approx_ComputeCLine(Line, ...): the fields, then Perform(Line).
    pub fn with_line<F: AppContFunction + ?Sized>(
        line: &F,
        degreemin: i32,
        degreemax: i32,
        tolerance3d: f64,
        tolerance2d: f64,
        cutting: bool,
        first_c: Constraint,
        last_c: Constraint,
    ) -> Result<Self> {
        let mut c = Self::new(degreemin, degreemax, tolerance3d, tolerance2d, cutting, first_c, last_c);
        c.perform(line)?;
        Ok(c)
    }

    /// Perform(Line)
    pub fn perform<F: AppContFunction + ?Sized>(&mut self, line: &F) -> Result<()> {
        let mut begin = true;
        let mut ok = false;
        let mut thetol3d = precision::confusion();
        let mut thetol2d = precision::confusion();
        let ufirst = line.first_parameter();
        let ulast = line.last_parameter();
        let tol_u = if self.hang_checking {
            ((ulast - ufirst) * 1.0e-03).max(precision::confusion())
        } else {
            occt_bspl::epsilon(ufirst).max(occt_bspl::epsilon(ulast))
        };
        let mut myfirst_u = ufirst;
        let mut mylast_u = ulast;
        let mut a_max_segments = 0;
        let a_max_segments1 = self.max_segments - 1;
        let mut nb_cut = 0;
        let mut nb_imp = 0;
        let nb_comp = 10;

        if !self.cut {
            self.alldone = self.compute(line, ufirst, ulast, &mut thetol3d, &mut thetol2d)?;
            if !self.alldone {
                self.tolreached = false;
                self.firstparam.push(ufirst);
                self.lastparam.push(ulast);
                self.multi_curves.push(self.the_multi_curve.clone());
                self.tolers3d.push(self.currenttol3d);
                self.tolers2d.push(self.currenttol2d);
            }
        } else {
            let mut kept_multi_curve = MultiCurve::default();
            let mut kept_ufirst = 0.0;
            let mut kept_ulast = 0.0;
            let mut kept_t3d = f64::MAX;
            let mut kept_t2d = 0.0;

            loop {
                if !begin {
                    if ok {
                        myfirst_u = mylast_u;
                        mylast_u = ulast;
                        nb_cut = 0;
                        nb_imp = 0;
                        if (ulast - myfirst_u).abs() <= f64::EPSILON || a_max_segments >= self.max_segments {
                            self.alldone = true;
                            return Ok(());
                        }
                        kept_t3d = f64::MAX;
                        kept_t2d = 0.0;
                        kept_ufirst = myfirst_u;
                        kept_ulast = mylast_u;
                    } else {
                        if (thetol3d + thetol2d) < (kept_t3d + kept_t2d) {
                            kept_multi_curve = self.the_multi_curve.clone();
                            kept_ufirst = myfirst_u;
                            kept_ulast = mylast_u;
                            kept_t3d = thetol3d;
                            kept_t2d = thetol2d;
                            nb_imp += 1;
                        }
                        mylast_u = (myfirst_u + mylast_u) / 2.0;
                        nb_cut += 1;
                    }
                }

                ok = self.compute(line, myfirst_u, mylast_u, &mut thetol3d, &mut thetol2d)?;
                if ok {
                    a_max_segments += 1;
                }

                let mut stop_cutting = false;
                if self.hang_checking && nb_cut >= nb_comp {
                    if nb_cut > nb_imp + 1 {
                        stop_cutting = true;
                    }
                    nb_cut = 0;
                    nb_imp = 0;
                }
                if !ok && ((myfirst_u - mylast_u).abs() <= tol_u || a_max_segments >= a_max_segments1 || stop_cutting) {
                    ok = true;
                    if (thetol3d + thetol2d) < (kept_t3d + kept_t2d) {
                        kept_multi_curve = self.the_multi_curve.clone();
                        kept_ufirst = myfirst_u;
                        kept_ulast = mylast_u;
                        kept_t3d = thetol3d;
                        kept_t2d = thetol2d;
                    }
                    mylast_u = kept_ulast;
                    self.tolreached = false;
                    self.multi_curves.push(kept_multi_curve.clone());
                    a_max_segments += 1;
                    self.tolers3d.push(kept_t3d);
                    self.tolers2d.push(kept_t2d);
                    self.firstparam.push(kept_ufirst);
                    self.lastparam.push(kept_ulast);
                }
                begin = false;
            }
        }
        Ok(())
    }

    /// Compute(Line, Ufirst, Ulast, TheTol3d, TheTol2d)
    fn compute<F: AppContFunction + ?Sized>(
        &mut self,
        line: &F,
        ufirst: f64,
        ulast: f64,
        the_tol3d: &mut f64,
        the_tol2d: &mut f64,
    ) -> Result<bool> {
        let nb_points_max = 24;
        let min_ratio = 0.05;
        let max_deg = 8;
        let mut prev_curve = MultiCurve::default();
        let mut prev_tol3d = f64::MAX;
        let mut prev_tol2d = f64::MAX;
        let mut prev_is_ok = false;
        let mut inv_order = self.inv_order;
        if inv_order
            && self.degremax > max_deg
            && (ulast - ufirst) / (line.last_parameter() - line.first_parameter()) < min_ratio
        {
            inv_order = false;
        }
        if inv_order {
            let mut deg = self.degremax;
            while deg >= self.degremin {
                let nb_points = (2 * deg + 1).min(nb_points_max);
                let mut lsq = LeastSquare::new(line, ufirst, ulast, self.first_c, self.last_c, deg, nb_points)?;
                self.nb_lsq += 1;
                let mydone = lsq.is_done();
                if mydone {
                    let (_, t3, t2) = lsq.error();
                    *the_tol3d = t3;
                    *the_tol2d = t2;
                    if *the_tol3d <= self.tol3d && *the_tol2d <= self.tol2d {
                        if deg == self.degremin {
                            self.tolreached = true;
                            self.multi_curves.push(lsq.value().clone());
                            self.firstparam.push(ufirst);
                            self.lastparam.push(ulast);
                            self.tolers3d.push(*the_tol3d);
                            self.tolers2d.push(*the_tol2d);
                            return Ok(true);
                        }
                        prev_tol3d = *the_tol3d;
                        prev_tol2d = *the_tol2d;
                        prev_curve = lsq.value().clone();
                        prev_is_ok = true;
                        deg -= 1;
                        continue;
                    } else if prev_is_ok {
                        self.tolreached = true;
                        *the_tol3d = prev_tol3d;
                        *the_tol2d = prev_tol2d;
                        self.multi_curves.push(prev_curve);
                        self.firstparam.push(ufirst);
                        self.lastparam.push(ulast);
                        self.tolers3d.push(prev_tol3d);
                        self.tolers2d.push(prev_tol2d);
                        return Ok(true);
                    }
                } else if prev_is_ok {
                    self.tolreached = true;
                    *the_tol3d = prev_tol3d;
                    *the_tol2d = prev_tol2d;
                    self.multi_curves.push(prev_curve);
                    self.firstparam.push(ufirst);
                    self.lastparam.push(ulast);
                    self.tolers3d.push(prev_tol3d);
                    self.tolers2d.push(prev_tol2d);
                    return Ok(true);
                }
                if !prev_is_ok && deg == self.degremax {
                    self.the_multi_curve = lsq.value().clone();
                    self.currenttol3d = *the_tol3d;
                    self.currenttol2d = *the_tol2d;
                    break;
                }
                deg -= 1;
            }
        } else {
            for deg in self.degremin..=self.degremax {
                let nb_points = (2 * deg + 1).min(nb_points_max);
                let mut lsq = LeastSquare::new(line, ufirst, ulast, self.first_c, self.last_c, deg, nb_points)?;
                self.nb_lsq += 1;
                let mydone = lsq.is_done();
                if mydone {
                    let (_, t3, t2) = lsq.error();
                    *the_tol3d = t3;
                    *the_tol2d = t2;
                    if *the_tol3d <= self.tol3d && *the_tol2d <= self.tol2d {
                        self.tolreached = true;
                        self.multi_curves.push(lsq.value().clone());
                        self.firstparam.push(ufirst);
                        self.lastparam.push(ulast);
                        self.tolers3d.push(*the_tol3d);
                        self.tolers2d.push(*the_tol2d);
                        return Ok(true);
                    }
                }
                if deg == self.degremax {
                    self.the_multi_curve = lsq.value().clone();
                    self.currenttol3d = *the_tol3d;
                    self.currenttol2d = *the_tol2d;
                }
            }
        }
        Ok(false)
    }

    pub fn set_degrees(&mut self, degreemin: i32, degreemax: i32) {
        self.degremin = degreemin;
        self.degremax = degreemax;
    }
    pub fn set_tolerances(&mut self, tolerance3d: f64, tolerance2d: f64) {
        self.tol3d = tolerance3d;
        self.tol2d = tolerance2d;
    }
    pub fn set_constraints(&mut self, first_c: Constraint, last_c: Constraint) {
        self.first_c = first_c;
        self.last_c = last_c;
    }
    pub fn set_max_segments(&mut self, n: i32) {
        self.max_segments = n;
    }
    pub fn set_inv_order(&mut self, b: bool) {
        self.inv_order = b;
    }
    pub fn set_hang_checking(&mut self, b: bool) {
        self.hang_checking = b;
    }
    pub fn is_all_approximated(&self) -> bool {
        self.alldone
    }
    pub fn is_tolerance_reached(&self) -> bool {
        self.tolreached
    }
    /// Error(Index): (tol3d, tol2d), Index from 1.
    pub fn error(&self, index: i32) -> (f64, f64) {
        (self.tolers3d[(index - 1) as usize], self.tolers2d[(index - 1) as usize])
    }
    pub fn nb_multi_curves(&self) -> i32 {
        self.multi_curves.len() as i32
    }
    /// Value(Index), Index from 1.
    pub fn value(&self, index: i32) -> &MultiCurve {
        &self.multi_curves[(index - 1) as usize]
    }
    /// Parameters(Index): (firstp, lastp).
    pub fn parameters(&self, index: i32) -> (f64, f64) {
        (self.firstparam[(index - 1) as usize], self.lastparam[(index - 1) as usize])
    }
}
