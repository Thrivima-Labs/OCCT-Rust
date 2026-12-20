//! Approx_BSplComputeLine.gxx: approximation of a MultiLine by one B-spline MultiCurve. Degrees grow from the
//! minimum to the maximum; with cutting, the number of uniformly placed knots grows until the tolerances are met
//! or there are too few points, when the line is interpolated (cubic with end tangents). OCCT instantiates it as
//! AppDef_BSplineCompute (GeomAPI_PointsToBSpline, BRepFill), and in GeomInt/BRepApprox.

use crate::app_par_curves::{Constraint, ConstraintCouple, MultiBSpCurve};
use crate::error::Result;
use crate::gradient::{bsp_gradient, gradient};
use crate::least_square::LeastSquare;
use crate::line_tool::MultiLineTool;
use occt_math::Vector;

/// Approx_ParametrizationType
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ParametrizationType {
    ChordLength,
    Centripetal,
    IsoParametric,
}

impl ParametrizationType {
    pub fn from_i32(v: i32) -> Self {
        match v {
            0 => ParametrizationType::ChordLength,
            1 => ParametrizationType::Centripetal,
            _ => ParametrizationType::IsoParametric,
        }
    }
}

/// One attempt of Compute, for comparing the search path with OCCT (not part of OCCT's interface).
#[derive(Clone, Debug, PartialEq)]
pub struct Attempt {
    pub nbknots: i32,
    pub degree: i32,
    /// 0 least squares, 1 B-spline gradient, 2 Bezier gradient, 3 interpolation
    pub method: i32,
    pub done: bool,
    pub tol3d: f64,
    pub tol2d: f64,
}

/// Approx_BSplComputeLine
#[derive(Clone, Debug)]
pub struct BSplComputeLine {
    first_param: Option<Vec<f64>>,
    first_param_lower: i32,
    par: ParametrizationType,
    periodic: bool,
    degremin: i32,
    degremax: i32,
    tol3d: f64,
    tol2d: f64,
    squares: bool,
    cut: bool,
    itermax: i32,
    alldone: bool,
    cont: i32,
    first_c: Constraint,
    last_c: Constraint,
    real_first_c: Constraint,
    real_last_c: Constraint,
    knots: Option<Vec<f64>>,
    mults: Option<Vec<i32>>,
    current_tol3d: f64,
    current_tol2d: f64,
    tol_reached: bool,
    lambda1: f64,
    lambda2: f64,
    parameters: Option<(i32, Vec<f64>)>,
    value: MultiBSpCurve,
    /// Every Compute attempt in order.
    pub trace: Vec<Attempt>,
}

const REAL_LAST: f64 = f64::MAX;

impl BSplComputeLine {
    /// Approx_BSplComputeLine(degreemin, degreemax, Tolerance3d, Tolerance2d, NbIterations, cutting,
    /// parametrization, Squares): set up, Perform not called.
    #[allow(clippy::too_many_arguments)]
    pub fn new(degreemin: i32, degreemax: i32, tol3d: f64, tol2d: f64, nb_iterations: i32, cutting: bool, par: ParametrizationType, squares: bool) -> Self {
        BSplComputeLine {
            first_param: None,
            first_param_lower: 1,
            par,
            periodic: false,
            degremin: degreemin,
            degremax: degreemax,
            tol3d,
            tol2d,
            squares,
            cut: cutting,
            itermax: nb_iterations,
            alldone: false,
            cont: -1,
            first_c: Constraint::TangencyPoint,
            last_c: Constraint::TangencyPoint,
            real_first_c: Constraint::NoConstraint,
            real_last_c: Constraint::NoConstraint,
            knots: None,
            mults: None,
            current_tol3d: REAL_LAST,
            current_tol2d: REAL_LAST,
            tol_reached: false,
            lambda1: 0.0,
            lambda2: 0.0,
            parameters: None,
            value: MultiBSpCurve::default(),
            trace: Vec::new(),
        }
    }

    /// The constructors taking Parameters: IsoParametric is kept for Par (it is not used with given parameters).
    #[allow(clippy::too_many_arguments)]
    pub fn with_parameters(parameters: &Vector, degreemin: i32, degreemax: i32, tol3d: f64, tol2d: f64, nb_iterations: i32, cutting: bool, squares: bool) -> Self {
        let mut s = Self::new(degreemin, degreemax, tol3d, tol2d, nb_iterations, cutting, ParametrizationType::IsoParametric, squares);
        s.set_parameters(parameters);
        s
    }

    /// SetParameters: value `i` of `p` (from its lower bound) goes to point `i + FirstPoint - 1`.
    pub fn set_parameters(&mut self, p: &Vector) {
        self.first_param = Some(p.as_slice().to_vec());
        self.first_param_lower = p.lower();
    }

    #[allow(clippy::too_many_arguments)]
    pub fn init(&mut self, degreemin: i32, degreemax: i32, tol3d: f64, tol2d: f64, nb_iterations: i32, cutting: bool, par: ParametrizationType, squares: bool) {
        self.degremin = degreemin;
        self.degremax = degreemax;
        self.tol3d = tol3d;
        self.tol2d = tol2d;
        self.par = par;
        self.squares = squares;
        self.cut = cutting;
        self.itermax = nb_iterations;
    }
    pub fn set_knots(&mut self, k: &[f64]) {
        self.knots = Some(k.to_vec());
    }
    pub fn set_knots_and_multiplicities(&mut self, k: &[f64], m: &[i32]) {
        self.knots = Some(k.to_vec());
        self.mults = Some(m.to_vec());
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
    pub fn set_periodic(&mut self, p: bool) {
        self.periodic = p;
    }
    pub fn set_continuity(&mut self, c: i32) {
        self.cont = c;
    }
    pub fn is_all_approximated(&self) -> bool {
        self.alldone
    }
    pub fn is_tolerance_reached(&self) -> bool {
        self.tol_reached
    }
    pub fn error(&self) -> (f64, f64) {
        (self.current_tol3d, self.current_tol2d)
    }
    pub fn value(&self) -> &MultiBSpCurve {
        &self.value
    }
    /// Parameters(): (lower bound, values).
    pub fn parameters(&self) -> Option<(i32, &[f64])> {
        self.parameters.as_ref().map(|(l, v)| (*l, v.as_slice()))
    }

    fn compute_parameters<L: MultiLineTool>(&self, line: &L, first_p: i32, last_p: i32, the_parameters: &mut Vector) {
        let anbp = last_p - first_p + 1;
        the_parameters[first_p] = 0.0;
        if anbp == 2 {
            the_parameters[last_p] = 1.0;
        } else if self.par == ParametrizationType::ChordLength || self.par == ParametrizationType::Centripetal {
            let (n3, n2) = (line.nb_p3d() as usize, line.nb_p2d() as usize);
            let mut p = vec![[0.0; 3]; n3];
            let mut pp = vec![[0.0; 3]; n3];
            let mut p2 = vec![[0.0; 2]; n2];
            let mut pp2 = vec![[0.0; 2]; n2];
            for i in first_p + 1..=last_p {
                line.value(i - 1, &mut p, &mut p2);
                line.value(i, &mut pp, &mut pp2);
                let mut dist = 0.0;
                for j in 0..n3 {
                    // gp_Pnt::SquareDistance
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
            for i in first_p + 1..=last_p {
                the_parameters[i] /= the_parameters[last_p];
            }
        } else {
            for i in first_p + 1..=last_p {
                the_parameters[i] = (i as f64 - first_p as f64) / (last_p as f64 - first_p as f64);
            }
        }
    }

    /// Perform(Line)
    pub fn perform<L: MultiLineTool>(&mut self, line: &L) -> Result<()> {
        self.find_real_constraints(line);
        let the_first_pt = line.first_point();
        let the_last_pt = line.last_point();
        let (myfirstpt, mylastpt) = (the_first_pt, the_last_pt);
        let constraints = [ConstraintCouple::new(myfirstpt, self.real_first_c), ConstraintCouple::new(mylastpt, self.real_last_c)];
        let mut the_param = Vector::with_value(the_first_pt, the_last_pt, 0.0);
        self.fill_param(line, &mut the_param);
        self.parameters = Some((the_param.lower(), the_param.as_slice().to_vec()));
        let mut nbknots = 2;
        self.alldone = false;
        if !self.cut {
            if self.knots.is_none() {
                let theknots = [0.0, 1.0];
                let mut themults = [0, 0];
                self.alldone = self.compute(line, &constraints, myfirstpt, mylastpt, &the_param, &theknots, &mut themults, 2)?;
            } else {
                let k = self.knots.clone().unwrap();
                let mut m = match &self.mults {
                    None => vec![0; k.len()],
                    Some(m) => m.clone(),
                };
                self.alldone = self.compute(line, &constraints, myfirstpt, mylastpt, &the_param, &k, &mut m, 2)?;
            }
        } else {
            let mut begin = true;
            loop {
                self.current_tol3d = REAL_LAST;
                self.current_tol2d = REAL_LAST;
                if self.knots.is_some() && begin {
                    let k = self.knots.clone().unwrap();
                    let mut m = match &self.mults {
                        None => vec![0; k.len()],
                        Some(m) => m.clone(),
                    };
                    self.alldone = self.compute(line, &constraints, myfirstpt, mylastpt, &the_param, &k, &mut m, k.len() as i32)?;
                    begin = false;
                } else {
                    let n = nbknots as usize;
                    let mut theknots = vec![0.0; n];
                    let mut themults = vec![0; n];
                    theknots[n - 1] = 1.0;
                    for i in 2..=nbknots - 1 {
                        let l = (mylastpt - myfirstpt) as f64 * (i - 1) as f64 / (nbknots - 1) as f64;
                        let ll = l as i32;
                        let a = l - ll as f64;
                        let p1 = the_param[ll + myfirstpt];
                        let p2 = the_param[ll + 1 + myfirstpt];
                        theknots[(i - 1) as usize] = (1. - a) * p1 + a * p2;
                    }
                    self.alldone = self.compute(line, &constraints, myfirstpt, mylastpt, &the_param, &theknots, &mut themults, nbknots)?;
                }
                if !self.alldone {
                    nbknots += 1;
                } else {
                    break;
                }
            }
        }
        Ok(())
    }

    fn fill_param<L: MultiLineTool>(&self, line: &L, the_param: &mut Vector) {
        let the_first_pt = line.first_point();
        match &self.first_param {
            None => self.compute_parameters(line, the_first_pt, line.last_point(), the_param),
            Some(v) => {
                let low = self.first_param_lower;
                for (k, &x) in v.iter().enumerate() {
                    let i = low + k as i32;
                    the_param[i + the_first_pt - 1] = x;
                }
            }
        }
    }

    #[allow(clippy::too_many_arguments)]
    fn compute<L: MultiLineTool>(
        &mut self,
        line: &L,
        constraints: &[ConstraintCouple],
        fpt: i32,
        lpt: i32,
        para: &Vector,
        knots: &[f64],
        mults: &mut [i32],
        nbknots_trace: i32,
    ) -> Result<bool> {
        let nbp = lpt - fpt + 1;
        self.lambda1 = 0.0;
        self.lambda2 = 0.0;
        let mut a_params = Vector::new(para.lower(), para.upper());
        let (rf, rl) = (self.real_first_c, self.real_last_c);
        for deg in self.degremin..=self.degremax {
            a_params.assign(para);
            let mut nbpoles;
            if self.mults.is_none() {
                let n = mults.len();
                mults[0] = deg + 1;
                mults[n - 1] = deg + 1;
                nbpoles = deg + 1;
                let multinter = if self.cont == -1 { 1 } else { 1.max(deg - self.cont) };
                for m in mults.iter_mut().take(n - 1).skip(1) {
                    *m = multinter;
                    nbpoles += multinter;
                }
            } else {
                nbpoles = -deg - 1 + mults.iter().sum::<i32>();
            }
            let mut nbpolestocompare = nbpoles;
            for c in [rf, rl] {
                if c == Constraint::TangencyPoint || c == Constraint::CurvaturePoint {
                    nbpolestocompare += 1;
                }
            }
            if nbpolestocompare > nbp {
                self.interpol(line)?;
                self.tol_reached = true;
                self.trace.push(Attempt { nbknots: nbknots_trace, degree: deg, method: 3, done: self.alldone, tol3d: self.current_tol3d, tol2d: self.current_tol2d });
                return Ok(true);
            }
            let my_scu: MultiBSpCurve;
            let (the_tol3d, the_tol2d);
            let method;
            if self.squares {
                method = 0;
                let mut sq = LeastSquare::new_bspline_with_parameters(line, knots, mults, fpt, lpt, rf, rl, &a_params, nbpoles);
                if sq.is_done() {
                    my_scu = sq.bspline_value()?.clone();
                    let (_, e3, e2) = sq.error()?;
                    the_tol3d = e3;
                    the_tol2d = e2;
                } else {
                    self.trace.push(Attempt { nbknots: nbknots_trace, degree: deg, method, done: false, tol3d: 0.0, tol2d: 0.0 });
                    continue;
                }
            } else if nbpoles != deg + 1 {
                method = 1;
                if deg == self.degremin && (rf >= Constraint::TangencyPoint || rl >= Constraint::TangencyPoint) {
                    let thefitt = LeastSquare::new_bspline_with_parameters(line, knots, mults, fpt, lpt, rf, rl, &a_params, nbpoles);
                    self.lambda1 = thefitt.first_lambda() * deg as f64;
                    self.lambda2 = thefitt.last_lambda() * deg as f64;
                }
                let l1 = self.lambda1 / deg as f64;
                let l2 = self.lambda2 / deg as f64;
                let g = bsp_gradient(line, fpt, lpt, constraints, &mut a_params, knots, mults, deg, self.tol3d, self.tol2d, self.itermax, Some((l1, l2)))?;
                if g.done {
                    my_scu = g.value;
                    the_tol3d = g.max_error3d;
                    the_tol2d = g.max_error2d;
                } else {
                    self.trace.push(Attempt { nbknots: nbknots_trace, degree: deg, method, done: false, tol3d: g.max_error3d, tol2d: g.max_error2d });
                    continue;
                }
            } else {
                method = 2;
                let g = gradient(line, fpt, lpt, constraints, &mut a_params, deg, self.tol3d, self.tol2d, self.itermax)?;
                if g.done {
                    if g.value.nb_curves() == 0 {
                        self.trace.push(Attempt { nbknots: nbknots_trace, degree: deg, method, done: false, tol3d: g.max_error3d, tol2d: g.max_error2d });
                        continue;
                    }
                    my_scu = MultiBSpCurve::from_curve(g.value, knots, mults);
                    the_tol3d = g.max_error3d;
                    the_tol2d = g.max_error2d;
                } else {
                    self.trace.push(Attempt { nbknots: nbknots_trace, degree: deg, method, done: false, tol3d: g.max_error3d, tol2d: g.max_error2d });
                    continue;
                }
            }
            self.trace.push(Attempt { nbknots: nbknots_trace, degree: deg, method, done: true, tol3d: the_tol3d, tol2d: the_tol2d });
            let save = !a_params.as_slice().iter().any(|&x| x <= -0.000001 || x >= 1.000001);
            if the_tol3d <= self.tol3d && the_tol2d <= self.tol2d {
                self.tol_reached = true;
                self.value = my_scu;
                self.current_tol3d = the_tol3d;
                self.current_tol2d = the_tol2d;
                if save {
                    self.save_params(&a_params);
                }
                return Ok(true);
            }
            if the_tol3d <= self.current_tol3d && the_tol2d <= self.current_tol2d {
                self.value = my_scu;
                self.current_tol3d = the_tol3d;
                self.current_tol2d = the_tol2d;
                if save {
                    self.save_params(&a_params);
                }
            }
        }
        Ok(false)
    }

    fn save_params(&mut self, a: &Vector) {
        if let Some((l, v)) = &mut self.parameters {
            for i in a.lower()..=a.upper() {
                v[(i - *l) as usize] = a[i];
            }
        }
    }

    fn find_real_constraints<L: MultiLineTool>(&mut self, line: &L) {
        self.real_first_c = self.first_c;
        self.real_last_c = self.last_c;
        let mut v3 = vec![[0.0; 3]; line.nb_p3d() as usize];
        let mut v2 = vec![[0.0; 2]; line.nb_p2d() as usize];
        for (pt, my, real) in [(line.first_point(), self.first_c, &mut self.real_first_c), (line.last_point(), self.last_c, &mut self.real_last_c)] {
            if my >= Constraint::TangencyPoint {
                let ok = line.tangency(pt, &mut v3, &mut v2);
                *real = Constraint::PassPoint;
                if ok {
                    *real = Constraint::TangencyPoint;
                    // OCCT checks the tangency again (not the curvature) before accepting a curvature point.
                    if my == Constraint::CurvaturePoint && line.tangency(pt, &mut v3, &mut v2) {
                        *real = Constraint::CurvaturePoint;
                    }
                }
            }
        }
    }

    fn ncol<L: MultiLineTool>(line: &L) -> usize {
        (3 * line.nb_p3d() + 2 * line.nb_p2d()) as usize
    }

    /// FirstTangencyVector / LastTangencyVector: the line's tangents, else the derivative of a parabola fitted
    /// through 3 points at the end.
    fn end_tangency_vector<L: MultiLineTool>(&self, line: &L, index: i32, first: bool, v: &mut Vector) -> Result<()> {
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
            self.tangency_vector(line, &c, if first { 0.0 } else { 1.0 }, v)?;
        }
        Ok(())
    }

    fn tangency_vector<L: MultiLineTool>(&self, line: &L, c: &crate::app_par_curves::MultiCurve, u: f64, v: &mut Vector) -> Result<()> {
        let (n3, n2) = (line.nb_p3d(), line.nb_p2d());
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
        Ok(())
    }

    /// SearchFirstLambda / SearchLastLambda: the tangent length matching the first (last) chord, scaled to the
    /// first (last) knot span.
    fn search_lambda<L: MultiLineTool>(&self, line: &L, apar: &Vector, theknots: &[f64], v: &Vector, i1: i32, first: bool) -> f64 {
        let (n3, n2) = (line.nb_p3d() as usize, line.nb_p2d() as usize);
        let mut p1 = vec![[0.0; 3]; n3];
        let mut q1 = vec![[0.0; 3]; n3];
        let mut p2 = vec![[0.0; 2]; n2];
        let mut q2 = vec![[0.0; 2]; n2];
        line.value(i1, &mut p1, &mut p2);
        line.value(i1 + 1, &mut q1, &mut q2);
        let (u1, u2) = (apar[i1], apar[i1 + 1]);
        let low = v.lower();
        let nbknots = theknots.len();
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
        let span = if first { theknots[1] - theknots[0] } else { theknots[nbknots - 1] - theknots[nbknots - 2] };
        (s * lambda) * span / (theknots[nbknots - 1] - theknots[0])
    }

    /// Interpol: too few points for the requested poles.
    /// Interpol(Line) (public in OCCT): used directly by GeomAPI_PointsToBSplineSurface.
    pub fn interpol<L: MultiLineTool>(&mut self, line: &L) -> Result<()> {
        let deg = 3;
        self.cont = 2;
        let the_first_pt = line.first_point();
        let the_last_pt = line.last_point();
        let mut the_param = Vector::with_value(the_first_pt, the_last_pt, 0.0);
        self.fill_param(line, &mut the_param);
        let cons = Constraint::TangencyPoint;
        let nbpoints = the_last_pt - the_first_pt + 1;
        if nbpoints == 2 {
            let ncons = Constraint::NoConstraint;
            let mydeg = 1;
            let mut lsq = LeastSquare::with_parameters(line, the_first_pt, the_last_pt, ncons, ncons, &the_param, mydeg + 1);
            self.alldone = lsq.is_done();
            let k = [the_param[the_first_pt], the_param[the_last_pt]];
            let m = [mydeg + 1, mydeg + 1];
            self.value = MultiBSpCurve::from_curve(lsq.bezier_value()?, &k, &m);
            let (_, e3, e2) = lsq.error()?;
            self.current_tol3d = e3;
            self.current_tol2d = e2;
        } else {
            let nbpoles = nbpoints + 2;
            let nbknots = nbpoints as usize;
            let mut theknots = vec![0.0; nbknots];
            theknots[0] = the_param[the_first_pt];
            theknots[nbknots - 1] = the_param[the_last_pt];
            let mut themults = vec![0; nbknots];
            themults[0] = deg + 1;
            themults[nbknots - 1] = deg + 1;
            let low = the_param.lower();
            for i in 2..=nbknots as i32 - 1 {
                theknots[(i - 1) as usize] = the_param[i + low - 1];
                themults[(i - 1) as usize] = 1;
            }
            let nbp = Self::ncol(line) as i32;
            let mut v1 = Vector::new(1, nbp);
            let mut v2 = Vector::new(1, nbp);
            let (mut lambda1, mut lambda2);
            if nbpoints == 3 || nbpoints == 4 {
                self.end_tangency_vector(line, the_first_pt, true, &mut v1)?;
                lambda1 = self.search_lambda(line, &the_param, &theknots, &v1, the_first_pt, true);
                self.end_tangency_vector(line, the_last_pt, false, &mut v2)?;
                lambda2 = self.search_lambda(line, &the_param, &theknots, &v2, the_last_pt - 1, false);
                lambda1 /= deg as f64;
                lambda2 /= deg as f64;
            } else {
                let nnp = nbpoints.min(9);
                let nnpol = nnp;
                let lastp = the_last_pt.min(the_first_pt + nnp - 1);
                let mut sq1 = LeastSquare::new(line, the_first_pt, lastp, cons, cons, nnpol);
                let mut p1 = Vector::new(the_first_pt, lastp);
                for i in the_first_pt..=lastp {
                    p1[i] = the_param[i];
                }
                sq1.perform(&p1);
                let c1 = sq1.bezier_value()?;
                self.tangency_vector(line, &c1, 0.0, &mut v1)?;
                let firstp = the_first_pt.max(the_last_pt - nnp + 1);
                if firstp == the_first_pt && lastp == the_last_pt {
                    self.tangency_vector(line, &c1, 1.0, &mut v2)?;
                } else {
                    let mut sq2 = LeastSquare::new(line, firstp, the_last_pt, cons, cons, nnpol);
                    let mut p2 = Vector::new(firstp, the_last_pt);
                    for i in firstp..=the_last_pt {
                        p2[i] = the_param[i];
                    }
                    sq2.perform(&p2);
                    let c2 = sq2.bezier_value()?;
                    self.tangency_vector(line, &c2, 1.0, &mut v2)?;
                }
                lambda1 = 1. / deg as f64;
                lambda1 = lambda1 * (theknots[1] - theknots[0]) / (theknots[nbknots - 1] - theknots[0]);
                lambda2 = 1. / deg as f64;
                lambda2 = lambda2 * (theknots[nbknots - 1] - theknots[nbknots - 2]) / (theknots[nbknots - 1] - theknots[0]);
            }
            if self.periodic {
                // V1 = 0.5 * (V1 + V2): math_Vector operator+ then scalar multiply.
                for i in 1..=nbp {
                    v1[i] = 0.5 * (v1[i] + v2[i]);
                }
                v2.assign(&v1);
            }
            let mut sq = LeastSquare::new_bspline(line, &theknots, &themults, the_first_pt, the_last_pt, cons, cons, nbpoles);
            sq.perform_tangents(&the_param, &v1, &v2, lambda1, lambda2);
            self.alldone = sq.is_done();
            self.value = sq.bspline_value()?.clone();
            let (_, e3, e2) = sq.error()?;
            self.current_tol3d = e3;
            self.current_tol2d = e2;
            self.tol_reached = true;
        }
        self.parameters = Some((the_param.lower(), the_param.as_slice().to_vec()));
        Ok(())
    }
}
