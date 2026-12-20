//! Approx_ComputeLine.gxx (AppDef_Compute): approximation of a MultiLine by a sequence of Bezier MultiCurves.
//! Degrees grow from the minimum to the maximum on the whole line; with cutting, a part that cannot be
//! approximated is halved until it can, the rest of the line follows from its end. Parts too short for the
//! degrees are interpolated with end tangents (ComputeCurve). `spline_value` joins the pieces into one B-spline
//! (Approx_MCurvesToBSpCurve).

use crate::app_par_curves::{Constraint, ConstraintCouple, MultiBSpCurve, MultiCurve, MultiPoint};
use crate::bspl_compute_line::ParametrizationType;
use crate::error::{Error, Result};
use crate::gradient::gradient;
use crate::least_square::LeastSquare;
use crate::line_tool::{ApproxStatus, MultiLineTool};
use occt_convert::comp_bezier::CompBezierCurvesToBSplineCurve;
use occt_gp::{Pnt, Pnt2d};
use occt_math::Vector;

const REAL_LAST: f64 = f64::MAX;
/// gp::Resolution() (RealSmall)
const RESOLUTION: f64 = f64::MIN_POSITIVE;
/// Precision::SquareConfusion()
const SQ_TOL3D: f64 = 1.0e-7 * 1.0e-7;

/// Parameters with their lower index (an OCCT HArray1 of reals).
pub type Params = (i32, Vec<f64>);

fn to_params(v: &Vector) -> Params {
    (v.lower(), v.as_slice().to_vec())
}

/// Approx_ComputeLine
#[derive(Clone, Debug)]
pub struct ComputeLine {
    first_param: Option<Params>,
    par: ParametrizationType,
    degremin: i32,
    degremax: i32,
    tol3d: f64,
    tol2d: f64,
    squares: bool,
    cut: bool,
    itermax: i32,
    alldone: bool,
    /// None while OCCT's `tolreached` member is still uninitialised.
    tol_reached: Option<bool>,
    first_c: Constraint,
    last_c: Constraint,
    constraints: [ConstraintCouple; 2],
    multi_curves: Vec<MultiCurve>,
    par_seq: Vec<Params>,
    tolers3d: Vec<f64>,
    tolers2d: Vec<f64>,
    multi_line_nb: i32,
    is_clear: bool,
    the_multi_curve: MultiCurve,
    current_tol3d: f64,
    current_tol2d: f64,
    my_parameters: Option<Params>,
}

impl ComputeLine {
    fn blank(dmin: i32, dmax: i32, t3: f64, t2: f64, iters: i32, cut: bool, par: ParametrizationType, squares: bool) -> Self {
        ComputeLine {
            first_param: None,
            par,
            degremin: dmin,
            degremax: dmax,
            tol3d: t3,
            tol2d: t2,
            squares,
            cut,
            itermax: iters,
            alldone: false,
            tol_reached: None,
            first_c: Constraint::TangencyPoint,
            last_c: Constraint::TangencyPoint,
            constraints: [ConstraintCouple::default(), ConstraintCouple::default()],
            multi_curves: Vec::new(),
            par_seq: Vec::new(),
            tolers3d: Vec::new(),
            tolers2d: Vec::new(),
            multi_line_nb: 0,
            is_clear: false,
            the_multi_curve: MultiCurve::default(),
            current_tol3d: 0.0,
            current_tol2d: 0.0,
            my_parameters: None,
        }
    }

    /// Approx_ComputeLine(degreemin, degreemax, Tolerance3d, Tolerance2d, NbIterations, cutting, parametrization,
    /// Squares): set up, Perform not called. End constraints default to TangencyPoint.
    pub fn new(dmin: i32, dmax: i32, t3: f64, t2: f64, iters: i32, cut: bool, par: ParametrizationType, squares: bool) -> Self {
        Self::blank(dmin, dmax, t3, t2, iters, cut, par, squares)
    }

    /// Approx_ComputeLine(Parameters, degreemin, …, Squares): given parameters (lower index kept), IsoParametric.
    pub fn with_parameters(parameters: &Vector, dmin: i32, dmax: i32, t3: f64, t2: f64, iters: i32, cut: bool, squares: bool) -> Self {
        let mut s = Self::blank(dmin, dmax, t3, t2, iters, cut, ParametrizationType::IsoParametric, squares);
        s.first_param = Some(to_params(parameters));
        s
    }

    pub fn init(&mut self, dmin: i32, dmax: i32, t3: f64, t2: f64, iters: i32, cut: bool, par: ParametrizationType, squares: bool) {
        self.degremin = dmin;
        self.degremax = dmax;
        self.tol3d = t3;
        self.tol2d = t2;
        self.par = par;
        self.squares = squares;
        self.cut = cut;
        self.itermax = iters;
    }
    pub fn set_degrees(&mut self, dmin: i32, dmax: i32) {
        self.degremin = dmin;
        self.degremax = dmax;
    }
    pub fn set_tolerances(&mut self, t3: f64, t2: f64) {
        self.tol3d = t3;
        self.tol2d = t2;
    }
    pub fn set_constraints(&mut self, fc: Constraint, lc: Constraint) {
        self.first_c = fc;
        self.last_c = lc;
    }
    pub fn is_all_approximated(&self) -> bool {
        self.alldone
    }
    /// IsToleranceReached(); None where OCCT reads its uninitialised member.
    pub fn is_tolerance_reached(&self) -> Option<bool> {
        self.tol_reached
    }
    pub fn parametrization(&self) -> ParametrizationType {
        self.par
    }
    pub fn nb_multi_curves(&self) -> i32 {
        self.multi_curves.len() as i32
    }
    /// Value(Index), 1-based.
    pub fn value(&self, index: i32) -> Result<&MultiCurve> {
        self.multi_curves.get((index - 1) as usize).ok_or(Error::OutOfRange("Approx_ComputeLine::Value"))
    }
    /// Error(Index, tol3d, tol2d), 1-based.
    pub fn error(&self, index: i32) -> Result<(f64, f64)> {
        let i = (index - 1) as usize;
        match (self.tolers3d.get(i), self.tolers2d.get(i)) {
            (Some(a), Some(b)) => Ok((*a, *b)),
            _ => Err(Error::OutOfRange("Approx_ComputeLine::Error")),
        }
    }
    /// Parameters(Index), 1-based: (lower index, values).
    pub fn parameters(&self, index: i32) -> Result<&Params> {
        self.par_seq.get((index - 1) as usize).ok_or(Error::OutOfRange("Approx_ComputeLine::Parameters"))
    }
    /// SplineValue(): the pieces joined by Approx_MCurvesToBSpCurve.
    pub fn spline_value(&self) -> Result<MultiBSpCurve> {
        mcurves_to_bspcurve(&self.multi_curves)
    }

    fn append_the_curve(&mut self, myfirstpt: i32, mylen: i32) -> Result<()> {
        self.multi_curves.push(self.the_multi_curve.clone());
        self.tolers3d.push(self.current_tol3d);
        self.tolers2d.push(self.current_tol2d);
        let p = self.my_parameters.as_ref().ok_or(Error::NoSuchObject("Approx_ComputeLine: null parameters"))?;
        let my_par_len = p.1.len() as i32;
        let alen = if my_par_len > mylen { my_par_len } else { mylen };
        let mut v = Vec::with_capacity(alen as usize);
        for i in 0..alen as usize {
            v.push(*p.1.get(i).ok_or(Error::OutOfRange("Approx_ComputeLine: parameters"))?);
        }
        self.par_seq.push((myfirstpt, v));
        Ok(())
    }

    /// Perform(Line). OCCT's dead stores after a recursive Perform are kept (unused_assignments).
    #[allow(unused_assignments)]
    pub fn perform<L: MultiLineTool + Clone>(&mut self, line: &L) -> Result<()> {
        if !self.is_clear {
            self.multi_curves.clear();
            self.par_seq.clear();
            self.tolers3d.clear();
            self.tolers2d.clear();
            self.multi_line_nb = 0;
        } else {
            self.is_clear = false;
        }
        let (mut finish, mut begin, mut ok, mut go_up) = (false, true, false, false);
        let the_first_pt = line.first_point();
        let the_last_pt = line.last_point();
        let mut myfirstpt = the_first_pt;
        let mut mylastpt = the_last_pt;
        let mut couple1 = ConstraintCouple::new(myfirstpt, self.first_c);
        let mut couple2 = ConstraintCouple::new(mylastpt, self.last_c);
        self.constraints = [couple1, couple2];
        let mut the_param = Vector::new(the_first_pt, the_last_pt);

        if !self.cut {
            match &self.first_param {
                None => self.compute_parameters(line, the_first_pt, the_last_pt, &mut the_param),
                Some((lo, v)) => {
                    for (k, x) in v.iter().enumerate() {
                        let i = lo + k as i32;
                        the_param[i + the_first_pt - 1] = *x;
                    }
                }
            }
            self.the_multi_curve = MultiCurve::default();
            let mut indbad = 0;
            self.alldone = self.compute(line, myfirstpt, mylastpt, &mut the_param, &mut indbad)?;
            if indbad != 0 {
                let mut other = line.clone();
                if line.make_ml_one_more_point(myfirstpt, mylastpt, indbad, &mut other) {
                    self.is_clear = true;
                    self.perform(&other)?;
                    self.alldone = true;
                }
            }
            if !self.alldone && self.the_multi_curve.nb_curves() > 0 {
                self.append_the_curve(myfirstpt, mylastpt - myfirstpt + 1)?;
            }
            return Ok(());
        }

        while !finish {
            let mut oldlastpt = mylastpt;
            if !begin {
                if !go_up {
                    if ok {
                        myfirstpt = mylastpt;
                        mylastpt = the_last_pt;
                        if myfirstpt == the_last_pt {
                            self.alldone = true;
                            return Ok(());
                        }
                    } else {
                        let nbp = mylastpt - myfirstpt + 1;
                        let status = line.what_status(myfirstpt, mylastpt);
                        if status == ApproxStatus::NoPointsAdded && nbp <= self.degremax + 1 {
                            let interpol = self.compute_curve(line, myfirstpt, mylastpt)?;
                            if interpol && mylastpt == the_last_pt {
                                self.alldone = true;
                                return Ok(());
                            }
                        }
                        mylastpt = (myfirstpt + mylastpt) / 2;
                    }
                }
                go_up = false;
            }
            let nbp = mylastpt - myfirstpt + 1;
            let status = line.what_status(myfirstpt, mylastpt);
            if nbp <= self.degremax + 5 {
                go_up = false;
                ok = true;
                if status == ApproxStatus::PointsAdded {
                    go_up = true;
                    let other1 = line.make_ml_between(myfirstpt, mylastpt, nbp - 1);
                    let nbpdsotherligne = other1.first_point() - other1.last_point();
                    if nbpdsotherligne == 0 || self.multi_line_nb >= 3 {
                        if myfirstpt == mylastpt {
                            break;
                        }
                        couple1.index = myfirstpt;
                        couple2.index = mylastpt;
                        self.constraints = [couple1, couple2];
                        let mut param = Vector::new(myfirstpt, mylastpt);
                        let save_par = self.par;
                        self.par = ParametrizationType::IsoParametric;
                        self.compute_parameters(line, myfirstpt, mylastpt, &mut param);
                        self.the_multi_curve = MultiCurve::default();
                        let mut indbad = 0;
                        ok = self.compute(line, myfirstpt, mylastpt, &mut param, &mut indbad)?;
                        let mut other2 = line.clone();
                        let mut made2 = false;
                        if indbad != 0 {
                            made2 = line.make_ml_one_more_point(myfirstpt, mylastpt, indbad, &mut other2);
                        }
                        if made2 {
                            self.is_clear = true;
                            self.par = save_par;
                            self.perform(&other2)?;
                            ok = true;
                        }
                        if !ok {
                            let (tt3d, tt2d) = (self.current_tol3d, self.current_tol2d);
                            let save_parameters = self.my_parameters.clone();
                            let save_multi_curve = self.the_multi_curve.clone();
                            self.par = if save_par != ParametrizationType::IsoParametric { save_par } else { ParametrizationType::ChordLength };
                            self.compute_parameters(line, myfirstpt, mylastpt, &mut param);
                            made2 = false;
                            indbad = 0;
                            ok = self.compute(line, myfirstpt, mylastpt, &mut param, &mut indbad)?;
                            if indbad != 0 {
                                made2 = line.make_ml_one_more_point(myfirstpt, mylastpt, indbad, &mut other2);
                            }
                            if made2 {
                                self.is_clear = true;
                                self.perform(&other2)?;
                                ok = true;
                            }
                            if !ok && tt3d <= self.current_tol3d && tt2d <= self.current_tol2d {
                                self.current_tol3d = tt3d;
                                self.current_tol2d = tt2d;
                                self.my_parameters = save_parameters;
                                self.the_multi_curve = save_multi_curve;
                            }
                        }
                        self.par = save_par;
                        if myfirstpt == the_last_pt {
                            self.alldone = true;
                            return Ok(());
                        }
                        oldlastpt = mylastpt;
                        if !ok {
                            self.tol_reached = Some(false);
                            if self.the_multi_curve.nb_curves() == 0 {
                                self.multi_curves.clear();
                                return Ok(());
                            }
                            let mut other3 = line.clone();
                            let mut made3 = false;
                            let mut indbad2 = 0;
                            if !check_multi_curve(&self.the_multi_curve, line, myfirstpt, mylastpt, &mut indbad2)? {
                                made3 = line.make_ml_one_more_point(myfirstpt, mylastpt, indbad2, &mut other3);
                            }
                            if made3 {
                                self.is_clear = true;
                                self.perform(&other3)?;
                                myfirstpt = mylastpt;
                                mylastpt = the_last_pt;
                            } else {
                                self.append_the_curve(myfirstpt, oldlastpt - myfirstpt + 1)?;
                            }
                        }
                        myfirstpt = oldlastpt;
                        mylastpt = the_last_pt;
                    } else {
                        self.is_clear = true;
                        self.multi_line_nb += 1;
                        self.perform(&other1)?;
                        myfirstpt = mylastpt;
                        mylastpt = the_last_pt;
                    }
                }
                if status == ApproxStatus::NoPointsAdded && !begin {
                    go_up = true;
                    self.tol_reached = Some(false);
                    if self.the_multi_curve.nb_curves() == 0 {
                        self.multi_curves.clear();
                        return Ok(());
                    }
                    self.append_the_curve(myfirstpt, oldlastpt - myfirstpt + 1)?;
                    myfirstpt = oldlastpt;
                    mylastpt = the_last_pt;
                } else if status == ApproxStatus::NoApproximation {
                    go_up = true;
                    myfirstpt = mylastpt;
                    mylastpt = the_last_pt;
                }
            }
            if myfirstpt == the_last_pt {
                finish = true;
                self.alldone = true;
                let _ = finish;
                return Ok(());
            }
            if !go_up {
                if myfirstpt == mylastpt {
                    break;
                }
                couple1.index = myfirstpt;
                couple2.index = mylastpt;
                self.constraints = [couple1, couple2];
                let mut param = Vector::new(myfirstpt, mylastpt);
                if begin {
                    match self.first_param.take() {
                        None => self.compute_parameters(line, myfirstpt, mylastpt, &mut param),
                        Some((lo, v)) => {
                            for (k, x) in v.iter().enumerate() {
                                param[lo + k as i32] = *x;
                            }
                        }
                    }
                    the_param.assign(&param);
                    begin = false;
                } else {
                    let pfirst = the_param[myfirstpt];
                    let plast = the_param[mylastpt];
                    for i in myfirstpt..=mylastpt {
                        param[i] = (the_param[i] - pfirst) / (plast - pfirst);
                    }
                }
                self.the_multi_curve = MultiCurve::default();
                let mut indbad = 0;
                ok = self.compute(line, myfirstpt, mylastpt, &mut param, &mut indbad)?;
                if myfirstpt == the_last_pt {
                    self.alldone = true;
                    return Ok(());
                }
            }
        }
        Ok(())
    }

    /// Parameters(Line, firstP, lastP, TheParameters)
    fn compute_parameters<L: MultiLineTool>(&self, line: &L, first_p: i32, last_p: i32, the_parameters: &mut Vector) {
        if self.par == ParametrizationType::ChordLength || self.par == ParametrizationType::Centripetal {
            let (n3, n2) = (line.nb_p3d() as usize, line.nb_p2d() as usize);
            the_parameters[first_p] = 0.0;
            let mut p = vec![[0.0; 3]; n3];
            let mut pp = vec![[0.0; 3]; n3];
            let mut p2 = vec![[0.0; 2]; n2];
            let mut pp2 = vec![[0.0; 2]; n2];
            for i in first_p + 1..=last_p {
                line.value(i - 1, &mut p, &mut p2);
                line.value(i, &mut pp, &mut pp2);
                let mut dist = 0.0;
                for j in 0..n3 {
                    let (dx, dy, dz) = (pp[j][0] - p[j][0], pp[j][1] - p[j][1], pp[j][2] - p[j][2]);
                    dist += dx * dx + dy * dy + dz * dz;
                }
                for j in 0..n2 {
                    let (dx, dy) = (pp2[j][0] - p2[j][0], pp2[j][1] - p2[j][1]);
                    dist += dx * dx + dy * dy;
                }
                dist = dist.sqrt();
                if self.par == ParametrizationType::ChordLength {
                    the_parameters[i] = the_parameters[i - 1] + dist;
                } else {
                    the_parameters[i] = the_parameters[i - 1] + dist.sqrt();
                }
            }
            for i in first_p..=last_p {
                the_parameters[i] /= the_parameters[last_p];
            }
        } else {
            for i in first_p..=last_p {
                the_parameters[i] = (i as f64 - first_p as f64) / (last_p as f64 - first_p as f64);
            }
        }
    }

    /// Compute(Line, fpt, lpt, Para, TheTol3d, TheTol2d, indbad)
    fn compute<L: MultiLineTool>(&mut self, line: &L, fpt: i32, lpt: i32, para: &mut Vector, indbad: &mut i32) -> Result<bool> {
        *indbad = 0;
        let nbp = lpt - fpt + 1;
        let par_sav = para.clone();
        let mut mdegmax = self.degremax;
        if nbp < mdegmax + 5 && self.cut {
            mdegmax = nbp - 5;
        }
        if mdegmax < self.degremin {
            mdegmax = self.degremin;
        }
        self.current_tol3d = REAL_LAST;
        self.current_tol2d = REAL_LAST;
        let mut deg = (nbp - 1).min(self.degremin);
        while deg <= mdegmax {
            let (mydone, my_scu, the_tol3d, the_tol2d);
            if self.squares {
                let mut sq = LeastSquare::with_parameters(line, fpt, lpt, self.first_c, self.last_c, para, deg + 1);
                mydone = sq.is_done();
                my_scu = sq.bezier_value()?;
                let (_, e3, e2) = sq.error()?;
                the_tol3d = e3;
                the_tol2d = e2;
            } else {
                let g = gradient(line, fpt, lpt, &self.constraints, para, deg, self.tol3d, self.tol2d, self.itermax)?;
                mydone = g.done;
                my_scu = g.value;
                if my_scu.nb_curves() == 0 {
                    deg += 1;
                    continue;
                }
                the_tol3d = g.max_error3d;
                the_tol2d = g.max_error2d;
            }
            let mut uu1 = para[para.lower()];
            let mut restau = false;
            for i in para.lower() + 1..=para.upper() {
                let uu2 = para[i];
                if uu2 <= uu1 {
                    restau = true;
                    break;
                }
                uu1 = uu2;
            }
            if restau {
                para.assign(&par_sav);
            }
            if mydone && the_tol3d <= self.tol3d && the_tol2d <= self.tol2d {
                self.tol_reached = Some(true);
                if !check_multi_curve(&my_scu, line, fpt, lpt, indbad)? {
                    return Ok(false);
                }
                self.multi_curves.push(my_scu);
                self.par_seq.push(to_params(para));
                self.tolers3d.push(the_tol3d);
                self.tolers2d.push(the_tol2d);
                return Ok(true);
            }
            if the_tol3d <= self.current_tol3d && the_tol2d <= self.current_tol2d {
                self.the_multi_curve = my_scu;
                self.current_tol3d = the_tol3d;
                self.current_tol2d = the_tol2d;
                self.my_parameters = Some(to_params(para));
            }
            deg += 1;
        }
        Ok(false)
    }

    /// ComputeCurve(Line, firstpt, lastpt): a straight segment for two points, else the interpolating Bezier
    /// with end tangents (degree nbp + 1).
    fn compute_curve<L: MultiLineTool>(&mut self, line: &L, firstpt: i32, lastpt: i32) -> Result<bool> {
        let nbp = lastpt - firstpt + 1;
        let mut para = Vector::new(firstpt, lastpt);
        self.compute_parameters(line, firstpt, lastpt, &mut para);
        let (n3, n2) = (line.nb_p3d() as usize, line.nb_p2d() as usize);
        if nbp == 2 {
            // The tangent parallelism test only feeds a debug message.
            let mut p1 = vec![[0.0; 3]; n3];
            let mut q1 = vec![[0.0; 2]; n2];
            let mut p2 = vec![[0.0; 3]; n3];
            let mut q2 = vec![[0.0; 2]; n2];
            line.value(firstpt, &mut p1, &mut q1);
            line.value(lastpt, &mut p2, &mut q2);
            let dmin = self.degremin;
            let mut scu = MultiCurve::new(dmin + 1);
            scu.set_value(1, MultiPoint { p3: p1.clone(), p2: q1.clone() })?;
            scu.set_value(dmin + 1, MultiPoint { p3: p2.clone(), p2: q2.clone() })?;
            for i in 2..=dmin {
                let f = (i - 1) as f64;
                let d = dmin as f64;
                let mut mp = MultiPoint::new(n3 as i32, n2 as i32);
                for j in 0..n3 {
                    for c in 0..3 {
                        mp.p3[j][c] = p1[j][c] + (p2[j][c] - p1[j][c]) * f / d;
                    }
                }
                for j in 0..n2 {
                    for c in 0..2 {
                        mp.p2[j][c] = q1[j][c] + (q2[j][c] - q1[j][c]) * f / d;
                    }
                }
                scu.set_value(i, mp)?;
            }
            self.tol_reached = Some(true);
            self.multi_curves.push(scu);
            self.par_seq.push(to_params(&para));
            self.tolers3d.push(1.0e-7);
            self.tolers2d.push(1.0e-9);
            return Ok(true);
        }
        let deg = nbp + 1;
        let cons = Constraint::TangencyPoint;
        let nc = (n3 * 3 + n2 * 2) as i32;
        let mut v1 = Vector::new(1, nc);
        let mut v2 = Vector::new(1, nc);
        self.tangency_vector(line, firstpt, true, &mut v1)?;
        let mut lambda1 = search_lambda(line, &para, &v1, firstpt, true);
        self.tangency_vector(line, lastpt, false, &mut v2)?;
        let mut lambda2 = search_lambda(line, &para, &v2, lastpt, false);
        let mut lsq = LeastSquare::with_parameters(line, firstpt, lastpt, cons, cons, &para, deg + 1);
        lambda1 /= deg as f64;
        lambda2 /= deg as f64;
        lsq.perform_tangents(&para, &v1, &v2, lambda1, lambda2);
        let mydone = lsq.is_done();
        let scu = lsq.bezier_value()?;
        if mydone {
            let (_, e3, e2) = lsq.error()?;
            self.tol_reached = Some(true);
            self.multi_curves.push(scu);
            self.par_seq.push(to_params(&para));
            self.tolers3d.push(e3);
            self.tolers2d.push(e2);
            return Ok(true);
        }
        Ok(mydone)
    }

    /// FirstTangencyVector / LastTangencyVector: the line's tangents, else the derivative of the parabola
    /// through the three end points.
    fn tangency_vector<L: MultiLineTool>(&self, line: &L, index: i32, first: bool, v: &mut Vector) -> Result<()> {
        let (n3, n2) = (line.nb_p3d(), line.nb_p2d());
        let mut t3 = vec![[0.0; 3]; n3 as usize];
        let mut t2 = vec![[0.0; 2]; n2 as usize];
        if line.tangency(index, &mut t3, &mut t2) {
            let mut j = 1;
            for t in &t3 {
                v[j] = t[0];
                v[j + 1] = t[1];
                v[j + 2] = t[2];
                j += 3;
            }
            j = n3 * 3 + 1;
            for t in &t2 {
                v[j] = t[0];
                v[j + 1] = t[1];
                j += 2;
            }
        } else {
            let (a, b) = if first { (index, index + 2) } else { (index - 2, index) };
            let mut mypar = Vector::new(a, b);
            self.compute_parameters(line, a, b, &mut mypar);
            let mut lsq = LeastSquare::with_parameters(line, a, b, Constraint::PassPoint, Constraint::PassPoint, &mypar, 3);
            let c = lsq.bezier_value()?;
            let u = if first { 0.0 } else { 1.0 };
            let mut j = 1;
            for i in 1..=n3 {
                let (_, d) = c.d1_3(i, u)?;
                v[j] = d[0];
                v[j + 1] = d[1];
                v[j + 2] = d[2];
                j += 3;
            }
            j = n3 * 3 + 1;
            for i in n3 + 1..=n3 + n2 {
                let (_, d) = c.d1_2(i, u)?;
                v[j] = d[0];
                v[j + 1] = d[1];
                j += 2;
            }
        }
        Ok(())
    }
}

/// SearchFirstLambda (first: points index, index + 1) / SearchLastLambda (index - 1, index).
fn search_lambda<L: MultiLineTool>(line: &L, the_param: &Vector, v: &Vector, index: i32, first: bool) -> f64 {
    let (n3, n2) = (line.nb_p3d() as usize, line.nb_p2d() as usize);
    let (i1, i2) = if first { (index, index + 1) } else { (index - 1, index) };
    let mut p1 = vec![[0.0; 3]; n3];
    let mut q1 = vec![[0.0; 3]; n3];
    let mut p2 = vec![[0.0; 2]; n2];
    let mut q2 = vec![[0.0; 2]; n2];
    line.value(i1, &mut p1, &mut p2);
    line.value(i2, &mut q1, &mut q2);
    let (u1, u2) = (the_param[i1], the_param[i2]);
    let low = v.lower();
    let (lambda, s);
    if n3 != 0 {
        let d = [q1[0][0] - p1[0][0], q1[0][1] - p1[0][1], q1[0][2] - p1[0][2]];
        let myv = [v[low], v[low + 1], v[low + 2]];
        let dm = (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt();
        let vm = (myv[0] * myv[0] + myv[1] * myv[1] + myv[2] * myv[2]).sqrt();
        lambda = dm / (vm * (u2 - u1));
        s = if d[0] * myv[0] + d[1] * myv[1] + d[2] * myv[2] > 0.0 { 1.0 } else { -1.0 };
    } else {
        let d = [q2[0][0] - p2[0][0], q2[0][1] - p2[0][1]];
        let myv = [v[low], v[low + 1]];
        let dm = (d[0] * d[0] + d[1] * d[1]).sqrt();
        let vm = (myv[0] * myv[0] + myv[1] * myv[1]).sqrt();
        lambda = dm / (vm * (u2 - u1));
        s = if d[0] * myv[0] + d[1] * myv[1] > 0.0 { 1.0 } else { -1.0 };
    }
    s * lambda
}

fn sub3(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}
fn mag3(a: [f64; 3]) -> f64 {
    (a[0] * a[0] + a[1] * a[1] + a[2] * a[2]).sqrt()
}
fn div3(a: [f64; 3], s: f64) -> [f64; 3] {
    [a[0] / s, a[1] / s, a[2] / s]
}
fn dot3(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
fn sqdist3(a: [f64; 3], b: [f64; 3]) -> f64 {
    let d = sub3(b, a);
    d[0] * d[0] + d[1] * d[1] + d[2] * d[2]
}
fn sub2(a: [f64; 2], b: [f64; 2]) -> [f64; 2] {
    [a[0] - b[0], a[1] - b[1]]
}
fn sqmag2(a: [f64; 2]) -> f64 {
    a[0] * a[0] + a[1] * a[1]
}
fn div2(a: [f64; 2], s: f64) -> [f64; 2] {
    [a[0] / s, a[1] / s]
}
fn dot2(a: [f64; 2], b: [f64; 2]) -> f64 {
    a[0] * b[0] + a[1] * b[1]
}
fn sqdist2(a: [f64; 2], b: [f64; 2]) -> f64 {
    let d = sub2(b, a);
    d[0] * d[0] + d[1] * d[1]
}
/// gp_Vec(P1, P2).Normalize() (D = Magnitude, then each coordinate / D)
fn unit3(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    let v = sub3(b, a);
    div3(v, mag3(v))
}
fn unit2(a: [f64; 2], b: [f64; 2]) -> [f64; 2] {
    let v = sub2(b, a);
    div2(v, sqmag2(v).sqrt())
}

/// CheckMultiCurve: looks for a loop (a pole polygon turning back) in a single-curve approximation whose
/// points do not turn back; `indbad` is then the point after the longest chord.
fn check_multi_curve<L: MultiLineTool>(mc: &MultiCurve, line: &L, indfirst: i32, indlast: i32, indbad: &mut i32) -> Result<bool> {
    let nbp3d = line.nb_p3d();
    let nbp2d = line.nb_p2d();
    let coeff = 4.0;
    if nbp3d > 1 {
        return Ok(true);
    }
    let min_scal_prod = -0.9;
    *indbad = 0;
    let mut indbads = [0i32; 4];
    let nb_cur = mc.nb_curves();
    let mut loop_found = false;
    let mut p3 = vec![[0.0; 3]; nbp3d as usize];
    let mut p2 = vec![[0.0; 2]; nbp2d as usize];
    let mut pt3 = |k: i32, p2: &mut Vec<[f64; 2]>| {
        line.value(k, &mut p3, p2);
        p3[0]
    };
    if mc.dimension(1)? == 3 {
        let poles = mc.curve3(1);
        let n = poles.len() as i32;
        let pole = |k: i32| poles[(k - 1) as usize];
        let mut first_vec = [0.0; 3];
        let mut indp = 2;
        while indp <= n {
            first_vec = sub3(pole(indp), pole(1));
            indp += 1;
            let len = mag3(first_vec);
            if len > RESOLUTION {
                first_vec = div3(first_vec, len);
                break;
            }
        }
        let mut mid = pole(indp - 1);
        while indp <= n {
            let mut second = sub3(pole(indp), mid);
            let len = mag3(second);
            if len <= RESOLUTION {
                indp += 1;
                continue;
            }
            second = div3(second, len);
            if dot3(first_vec, second) < min_scal_prod {
                loop_found = true;
                break;
            }
            first_vec = second;
            mid = pole(indp);
            indp += 1;
        }
        if loop_found {
            'outer: for first_ind in indfirst..=indlast - 2 {
                let first_pnt = pt3(first_ind, &mut p2);
                for k in first_ind + 1..indlast {
                    let pnt1 = pt3(k, &mut p2);
                    let pnt2 = pt3(k + 1, &mut p2);
                    if sqdist3(first_pnt, pnt1) <= SQ_TOL3D || sqdist3(first_pnt, pnt2) <= SQ_TOL3D {
                        loop_found = false;
                        break 'outer;
                    }
                    if dot3(unit3(first_pnt, pnt1), unit3(first_pnt, pnt2)) < min_scal_prod {
                        loop_found = false;
                        break 'outer;
                    }
                }
            }
        }
        if loop_found {
            let mut max_sq = 0.0;
            let mut min_sq = REAL_LAST;
            for k in indfirst + 1..=indlast {
                let prev = pt3(k - 1, &mut p2);
                let cur = pt3(k, &mut p2);
                let d = sqdist3(prev, cur);
                if d > max_sq {
                    max_sq = d;
                    indbads[1] = k;
                }
                if d > RESOLUTION && d < min_sq {
                    min_sq = d;
                }
            }
            if max_sq / min_sq < coeff {
                loop_found = false;
            } else {
                for indcur in 2..=nb_cur {
                    max_sq = 0.0;
                    for k in indfirst + 1..=indlast {
                        pt3(k - 1, &mut p2);
                        let prev = p2[(indcur - 2) as usize];
                        pt3(k, &mut p2);
                        let cur = p2[(indcur - 2) as usize];
                        let d = sqdist2(prev, cur);
                        if d > max_sq {
                            max_sq = d;
                            indbads[indcur as usize] = k;
                        }
                    }
                }
            }
        }
    } else {
        let poles = mc.curve2(1);
        let n = poles.len() as i32;
        let pole = |k: i32| poles[(k - 1) as usize];
        let eps = occt_bspl::epsilon(1.0);
        let sq_norm_tol = eps * eps;
        let mut first_vec = sub2(pole(2), pole(1));
        if sqmag2(first_vec) < sq_norm_tol {
            *indbad = indfirst + 1;
            return Ok(false);
        }
        // OCCT divides by sqrt(aSqNormToler), not by the vector's norm.
        first_vec = div2(first_vec, sq_norm_tol.sqrt());
        let mut mid = pole(2);
        for k in 3..=n {
            let mut second = sub2(pole(k), mid);
            let sq = sqmag2(second);
            if sq < sq_norm_tol {
                *indbad = indfirst + k - 1;
                return Ok(false);
            }
            second = div2(second, sq.sqrt());
            if dot2(first_vec, second) < min_scal_prod {
                loop_found = true;
                break;
            }
            first_vec = second;
            mid = pole(k);
        }
        let mut pt2 = |k: i32, idx: usize| {
            line.value(k, &mut p3, &mut p2);
            p2[idx]
        };
        if loop_found {
            'outer2: for first_ind in indfirst..=indlast - 2 {
                let first_pnt = pt2(first_ind, 0);
                for k in first_ind + 1..indlast {
                    let pnt1 = pt2(k, 0);
                    let pnt2 = pt2(k + 1, 0);
                    if sqdist2(first_pnt, pnt1) <= SQ_TOL3D || sqdist2(first_pnt, pnt2) <= SQ_TOL3D {
                        loop_found = false;
                        break 'outer2;
                    }
                    if dot2(unit2(first_pnt, pnt1), unit2(first_pnt, pnt2)) < min_scal_prod {
                        loop_found = false;
                        break 'outer2;
                    }
                }
            }
        }
        if loop_found {
            for indcur in 1..=nb_cur {
                let mut max_sq = 0.0;
                let mut min_sq = REAL_LAST;
                for k in indfirst + 1..=indlast {
                    let prev = pt2(k - 1, (indcur - 1) as usize);
                    let cur = pt2(k, (indcur - 1) as usize);
                    let d = sqdist2(prev, cur);
                    if d > max_sq {
                        max_sq = d;
                        indbads[indcur as usize] = k;
                    }
                    if d > RESOLUTION && d < min_sq {
                        min_sq = d;
                    }
                }
                if max_sq / min_sq < coeff {
                    loop_found = false;
                }
            }
        }
    }
    for &b in &indbads[1..=3] {
        if b != 0 {
            *indbad = b;
            break;
        }
    }
    if !loop_found {
        *indbad = 0;
    }
    Ok(!loop_found)
}

/// Approx_MCurvesToBSpCurve::Perform: Bezier MultiCurves joined into one B-spline MultiCurve (the first curve by
/// Convert_CompBezierCurves(2d)ToBSplineCurve, the others raised to its degree and laid on its knots).
pub fn mcurves_to_bspcurve(seq: &[MultiCurve]) -> Result<MultiBSpCurve> {
    let nbcu = seq.len();
    if nbcu == 0 {
        return Err(Error::OutOfRange("Approx_MCurvesToBSpCurve: no curve"));
    }
    if nbcu == 1 {
        let cu = seq[0].clone();
        let deg = cu.degree();
        return Ok(MultiBSpCurve::from_curve(cu, &[0.0, 1.0], &[deg + 1, deg + 1]));
    }
    let p = seq[nbcu - 1].value(1);
    let nb3d = p.nb_points();
    let nb2d = p.nb_points2d();
    let mut conv = CompBezierCurvesToBSplineCurve::<Pnt>::new(1.0e-4);
    let mut conv2d = CompBezierCurvesToBSplineCurve::<Pnt2d>::new(1.0e-4);
    let (knots, mults, deg): (Vec<f64>, Vec<i32>, i32);
    let (poles3, poles2): (Vec<[f64; 3]>, Vec<[f64; 2]>);
    if nb3d != 0 {
        for cu in seq {
            let pp: Vec<Pnt> = cu.curve3(1).iter().map(|q| Pnt::new(q[0], q[1], q[2])).collect();
            conv.add_curve(&pp);
        }
        conv.perform()?;
        knots = conv.knots().to_vec();
        mults = conv.mults().to_vec();
        deg = conv.degree();
        poles3 = conv.poles().iter().map(|q| [q.x(), q.y(), q.z()]).collect();
        poles2 = Vec::new();
    } else if nb2d != 0 {
        for cu in seq {
            let pp: Vec<Pnt2d> = cu.curve2(1).iter().map(|q| Pnt2d::new(q[0], q[1])).collect();
            conv2d.add_curve(&pp);
        }
        conv2d.perform()?;
        knots = conv2d.knots().to_vec();
        mults = conv2d.mults().to_vec();
        deg = conv2d.degree();
        poles3 = Vec::new();
        poles2 = conv2d.poles().iter().map(|q| [q.x(), q.y()]).collect();
    } else {
        return Ok(MultiBSpCurve::from_curve(MultiCurve::default(), &[], &[]));
    }
    let nbpolesspl = if nb3d != 0 { poles3.len() } else { poles2.len() };
    let mut tab_mu: Vec<MultiPoint> = Vec::with_capacity(nbpolesspl);
    for j in 0..nbpolesspl {
        let mut mp = MultiPoint::new(nb3d, nb2d);
        if nb3d != 0 {
            mp.set_point(1, poles3[j]);
        } else {
            mp.set_point2d(1 + nb3d, poles2[j]);
        }
        tab_mu.push(mp);
    }
    let (mut kpol, mut kpoles3d, mut kpoles2d) = (1usize, 1usize, 1usize);
    let thefirst = if nb3d != 0 { 1 } else { 2 };
    let m = |i: usize| -> Result<i32> { mults.get(i - 1).copied().ok_or(Error::OutOfRange("Approx_MCurvesToBSpCurve: mults")) };
    for i in 1..=nbcu {
        let cu = &seq[i - 1];
        let mydegre = cu.degree();
        let mut last = if m(i + 1)? == deg { deg + 1 } else { deg };
        if i == nbcu {
            last = deg + 1;
        }
        let mut first = 1;
        if i != 1 && (m(i)? == deg - 1 || m(i)? == deg) {
            first = 2;
        }
        for j in 2..=nb3d {
            kpol = kpoles3d;
            let the_poles = cu.curve3(j);
            let points: Vec<[f64; 3]> = if deg - mydegre > 0 {
                let mut out = vec![[0.0; 3]; (deg + 1) as usize];
                occt_bspl::bsplclib::bezier_increase_degree::<[f64; 3], 3>(deg, &the_poles, None, &mut out, None);
                out
            } else {
                the_poles
            };
            for k in first..=last {
                tab_mu.get_mut(kpol - 1).ok_or(Error::OutOfRange("Approx_MCurvesToBSpCurve: poles"))?.set_point(j, points[(k - 1) as usize]);
                kpol += 1;
            }
        }
        kpoles3d = kpol;
        for j in thefirst..=nb2d {
            kpol = kpoles2d;
            let the_poles = cu.curve2(j + nb3d);
            let points: Vec<[f64; 2]> = if deg - mydegre > 0 {
                let mut out = vec![[0.0; 2]; (deg + 1) as usize];
                occt_bspl::bsplclib::bezier_increase_degree::<[f64; 2], 2>(deg, &the_poles, None, &mut out, None);
                out
            } else {
                the_poles
            };
            for k in first..=last {
                tab_mu.get_mut(kpol - 1).ok_or(Error::OutOfRange("Approx_MCurvesToBSpCurve: poles"))?.set_point2d(j + nb3d, points[(k - 1) as usize]);
                kpol += 1;
            }
        }
        kpoles2d = kpol;
    }
    Ok(MultiBSpCurve::from_curve(MultiCurve { poles: tab_mu }, &knots, &mults))
}
