//! AppParCurves_Function / AppParCurves_BSpFunction (the squared-distance objective of the parameters), the
//! AppParCurves_Gradient / AppParCurves_BSpGradient optimisers (one Rogers–Fog projection step, then BFGS) and
//! their BFGS subclass (`AppDef_Gradient_BFGSOf…`, `AppDef_BSpGradient_BFGSOf…`: stop when the minimum stalls or
//! the tolerances are met). OCCT instantiates them as AppDef_ParFunctionOf…, AppDef_MyGradientbisOf…,
//! AppDef_BSpParFunctionOf…, AppDef_MyBSplGradientOf… (and the GeomInt/BRepApprox copies).
//!
//! Not ported: interior point constraints (`Contraintes`: a constraint couple at an index strictly between the
//! ends), which go through AppParCurves_ResolConstraint and math_Uzawa. The constructors return
//! `Error::NotImplemented` for them. The approximation drivers ported here (Approx_BSplComputeLine,
//! GeomAPI_PointsToBSpline) only constrain the ends.
//!
//! Faithful quirks: without interior constraints `Function::error` reads a matrix that is never written, so the
//! Bezier Gradient's per-point errors and average error are 0; the functions keep the gradient and value of the
//! last successful least-squares fit when a later fit fails (BFGS then sees stale values, as in OCCT).

use crate::app_par_curves::{Constraint, ConstraintCouple, MultiBSpCurve, MultiCurve};
use crate::error::{Error, Result};
use crate::least_square::LeastSquare;
use crate::line_tool::MultiLineTool;
use occt_bspl::bsplclib;
use occt_math::{Bfgs, MultipleVarFunction, MultipleVarFunctionWithGradient, Vector};

/// RealEpsilon()
const REAL_EPSILON: f64 = f64::EPSILON;

/// std::max / std::min with their NaN behaviour (the first argument unless the comparison holds).
#[inline]
pub(crate) fn cmax(a: f64, b: f64) -> f64 {
    if a < b {
        b
    } else {
        a
    }
}
#[inline]
pub(crate) fn cmin(a: f64, b: f64) -> f64 {
    if b < a {
        b
    } else {
        a
    }
}

/// AppParCurves_Function::FirstConstraint / LastConstraint: the constraint of the couple at `point`; when none
/// matches, the constraint of the last couple (OCCT's loop leaves `Cons` at the last value read).
pub fn constraint_at(constraints: &[ConstraintCouple], point: i32) -> Constraint {
    let mut cons = Constraint::NoConstraint;
    for c in constraints {
        cons = c.constraint;
        if c.index == point {
            break;
        }
    }
    cons
}

/// Adeb/Afin/Contraintes of the Function constructors.
fn has_interior_constraints(constraints: &[ConstraintCouple], fp: i32, lp: i32) -> bool {
    constraints.iter().any(|c| c.index != fp && c.index != lp && c.constraint >= Constraint::PassPoint)
}

/// Calls of the objective, for comparing optimiser paths with OCCT.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Calls {
    pub value: u32,
    pub gradient: u32,
    pub values: u32,
}

/// AppParCurves_Function (Bezier) without interior constraints.
pub struct ParFunction {
    lsq: LeastSquare,
    my_parameters: Vector,
    val_grad_f: Vector,
    nb_p: i32,
    fval: f64,
    err3d: f64,
    err2d: f64,
    my_multi_curve: MultiCurve,
    pub calls: Calls,
}

impl ParFunction {
    pub fn new<L: MultiLineTool>(ssp: &L, first_point: i32, last_point: i32, constraints: &[ConstraintCouple], parameters: &Vector, deg: i32) -> Result<Self> {
        if has_interior_constraints(constraints, first_point, last_point) {
            return Err(Error::NotImplemented("AppParCurves_Function with interior constraints (ResolConstraint)"));
        }
        let fc = constraint_at(constraints, first_point);
        let lc = constraint_at(constraints, last_point);
        let mut my_parameters = Vector::new(parameters.lower(), parameters.upper());
        my_parameters.assign(parameters);
        Ok(ParFunction {
            lsq: LeastSquare::new(ssp, first_point, last_point, fc, lc, deg + 1),
            my_parameters,
            val_grad_f: Vector::new(first_point, last_point),
            nb_p: last_point - first_point + 1,
            fval: 0.0,
            err3d: 0.0,
            err2d: 0.0,
            my_multi_curve: MultiCurve::new(deg + 1),
            calls: Calls::default(),
        })
    }

    fn eval_value(&mut self, x: &Vector, f: &mut f64) -> bool {
        self.my_parameters.assign(x);
        self.lsq.perform(&self.my_parameters);
        if !self.lsq.is_done() {
            return false;
        }
        let (fv, e3, e2) = self.lsq.error().expect("done");
        self.fval = fv;
        self.err3d = e3;
        self.err2d = e2;
        *f = fv;
        true
    }

    fn eval_perform(&mut self, x: &Vector) {
        self.my_parameters.assign(x);
        self.lsq.perform(&self.my_parameters);
        if !self.lsq.is_done() {
            return;
        }
        for j in self.my_parameters.lower()..=self.my_parameters.upper() {
            self.val_grad_f[j] = 0.0;
        }
        let (fv, e3, e2) = self.lsq.error_gradient(&mut self.val_grad_f).expect("done");
        self.fval = fv;
        self.err3d = e3;
        self.err2d = e2;
    }

    /// CurveValue(): StdFail_NotDone when the last fit failed.
    pub fn curve_value(&mut self) -> Result<MultiCurve> {
        self.my_multi_curve = self.lsq.bezier_value()?;
        Ok(self.my_multi_curve.clone())
    }
    /// Error(IPoint, CurveIndex): sqrt of a matrix only filled with interior constraints, so 0.
    pub fn error(&self, _ipoint: i32, _curve: i32) -> f64 {
        0.0
    }
    pub fn max_error3d(&self) -> f64 {
        self.err3d
    }
    pub fn max_error2d(&self) -> f64 {
        self.err2d
    }
    pub fn new_parameters(&self) -> &Vector {
        &self.my_parameters
    }
}

impl MultipleVarFunction for ParFunction {
    fn nb_variables(&self) -> i32 {
        self.nb_p
    }
    fn value(&mut self, x: &Vector, f: &mut f64) -> bool {
        self.calls.value += 1;
        self.eval_value(x, f)
    }
}

impl MultipleVarFunctionWithGradient for ParFunction {
    fn gradient(&mut self, x: &Vector, g: &mut Vector) -> bool {
        self.calls.gradient += 1;
        self.eval_perform(x);
        g.assign(&self.val_grad_f);
        true
    }
    fn values(&mut self, x: &Vector, f: &mut f64, g: &mut Vector) -> bool {
        self.calls.values += 1;
        self.eval_perform(x);
        *f = self.fval;
        g.assign(&self.val_grad_f);
        true
    }
}

/// AppParCurves_BSpFunction without interior constraints.
pub struct BSpParFunction {
    lsq: LeastSquare,
    my_parameters: Vector,
    val_grad_f: Vector,
    nb_p: i32,
    fval: f64,
    err3d: f64,
    err2d: f64,
    lambda1: f64,
    lambda2: f64,
    my_curve: MultiBSpCurve,
    pub calls: Calls,
}

impl BSpParFunction {
    #[allow(clippy::too_many_arguments)]
    pub fn new<L: MultiLineTool>(
        ssp: &L,
        first_point: i32,
        last_point: i32,
        constraints: &[ConstraintCouple],
        parameters: &Vector,
        knots: &[f64],
        mults: &[i32],
        nb_pol: i32,
    ) -> Result<Self> {
        if has_interior_constraints(constraints, first_point, last_point) {
            return Err(Error::NotImplemented("AppParCurves_BSpFunction with interior constraints (ResolConstraint)"));
        }
        let fc = constraint_at(constraints, first_point);
        let lc = constraint_at(constraints, last_point);
        let mut my_parameters = Vector::new(parameters.lower(), parameters.upper());
        my_parameters.assign(parameters);
        let mut my_curve = MultiBSpCurve::new(nb_pol);
        my_curve.set_knots(knots);
        my_curve.set_multiplicities(mults);
        Ok(BSpParFunction {
            lsq: LeastSquare::new_bspline(ssp, knots, mults, first_point, last_point, fc, lc, nb_pol),
            my_parameters,
            val_grad_f: Vector::new(first_point, last_point),
            nb_p: last_point - first_point + 1,
            fval: 0.0,
            err3d: 0.0,
            err2d: 0.0,
            lambda1: 0.0,
            lambda2: 0.0,
            my_curve,
            calls: Calls::default(),
        })
    }
    pub fn set_first_lambda(&mut self, l1: f64) {
        self.lambda1 = l1;
    }
    pub fn set_last_lambda(&mut self, l2: f64) {
        self.lambda2 = l2;
    }

    fn eval_value(&mut self, x: &Vector, f: &mut f64) -> bool {
        self.my_parameters.assign(x);
        self.lsq.perform_lambdas(&self.my_parameters, self.lambda1, self.lambda2);
        if !self.lsq.is_done() {
            return false;
        }
        let (fv, e3, e2) = self.lsq.error().expect("done");
        self.fval = fv;
        self.err3d = e3;
        self.err2d = e2;
        *f = fv;
        true
    }

    fn eval_perform(&mut self, x: &Vector) {
        self.my_parameters.assign(x);
        self.lsq.perform_lambdas(&self.my_parameters, self.lambda1, self.lambda2);
        if !self.lsq.is_done() {
            return;
        }
        for j in self.my_parameters.lower()..=self.my_parameters.upper() {
            self.val_grad_f[j] = 0.0;
        }
        let (fv, e3, e2) = self.lsq.error_gradient(&mut self.val_grad_f).expect("done");
        self.fval = fv;
        self.err3d = e3;
        self.err2d = e2;
    }

    /// CurveValue(): StdFail_NotDone when the last fit failed.
    pub fn curve_value(&mut self) -> Result<MultiBSpCurve> {
        self.my_curve = self.lsq.bspline_value()?.clone();
        Ok(self.my_curve.clone())
    }
    /// Error(IPoint, CurveIndex): the least-squares distance.
    pub fn error(&mut self, ipoint: i32, curve: i32) -> f64 {
        self.lsq.distance()[(ipoint, curve)]
    }
    pub fn max_error3d(&self) -> f64 {
        self.err3d
    }
    pub fn max_error2d(&self) -> f64 {
        self.err2d
    }
    pub fn new_parameters(&self) -> &Vector {
        &self.my_parameters
    }
    pub fn least_square(&self) -> &LeastSquare {
        &self.lsq
    }
}

impl MultipleVarFunction for BSpParFunction {
    fn nb_variables(&self) -> i32 {
        self.nb_p
    }
    fn value(&mut self, x: &Vector, f: &mut f64) -> bool {
        self.calls.value += 1;
        self.eval_value(x, f)
    }
}

impl MultipleVarFunctionWithGradient for BSpParFunction {
    fn gradient(&mut self, x: &Vector, g: &mut Vector) -> bool {
        self.calls.gradient += 1;
        self.eval_perform(x);
        g.assign(&self.val_grad_f);
        true
    }
    fn values(&mut self, x: &Vector, f: &mut f64, g: &mut Vector) -> bool {
        self.calls.values += 1;
        self.eval_perform(x);
        *f = self.fval;
        g.assign(&self.val_grad_f);
        true
    }
}

/// The error bounds the BFGS subclass reads from its function.
pub trait MaxErrors {
    fn max_errors(&self) -> (f64, f64);
}
impl MaxErrors for ParFunction {
    fn max_errors(&self) -> (f64, f64) {
        (self.err3d, self.err2d)
    }
}
impl MaxErrors for BSpParFunction {
    fn max_errors(&self) -> (f64, f64) {
        (self.err3d, self.err2d)
    }
}

/// AppParCurves_Gradient_BFGS / AppParCurves_BSpGradient_BFGS: math_BFGS(n, Eps, NbIterations, Eps) whose
/// IsSolutionReached also stops once both error bounds are within the tolerances. Returns the solver.
pub fn gradient_bfgs<F: MultipleVarFunctionWithGradient + MaxErrors>(f: &mut F, start: &Vector, tol3d: f64, tol2d: f64, eps: f64, nb_iterations: i32) -> Bfgs {
    let mut b = Bfgs::new(f.nb_variables(), eps, nb_iterations, eps);
    b.perform_with(f, start, |b, f| {
        let (tm, pm) = (b.current_minimum(), b.current_previous_minimum());
        let result = 2.0 * (tm - pm).abs() <= 1.0e-10 * (tm.abs() + pm.abs()) + 1.0e-12;
        let (e3, e2) = f.max_errors();
        let result2 = e3 <= tol3d && e2 <= tol2d;
        result || result2
    });
    b
}

/// The outcome of a Gradient / BSpGradient run.
#[derive(Clone, Debug)]
pub struct GradientResult<C> {
    pub value: C,
    pub done: bool,
    pub par_error: Vector,
    pub av_error: f64,
    pub max_error3d: f64,
    pub max_error2d: f64,
    /// BFGS iterations when it ran (`NbIterations` of a done solver), and the objective calls overall.
    pub bfgs_iterations: Option<i32>,
    pub bfgs_done: Option<bool>,
    pub calls: Calls,
}

fn points_of<L: MultiLineTool>(ssp: &L, j: i32, p3: &mut [[f64; 3]], p2: &mut [[f64; 2]]) {
    ssp.value(j, p3, p2);
}

/// AppParCurves_Gradient (Bezier). `parameters` is updated in place, as OCCT's `math_Vector&`.
#[allow(clippy::too_many_arguments)]
pub fn gradient<L: MultiLineTool>(
    ssp: &L,
    first_point: i32,
    last_point: i32,
    constraints: &[ConstraintCouple],
    parameters: &mut Vector,
    deg: i32,
    tol3d: f64,
    tol2d: f64,
    nb_iterations: i32,
) -> Result<GradientResult<MultiCurve>> {
    let nb_p3d = ssp.nb_p3d();
    let nb_p2d = ssp.nb_p2d();
    let nb_p = nb_p3d + nb_p2d;
    let mut par_error = Vector::with_value(first_point, last_point, 0.0);
    let mut fval = 0.0;
    let mut my_f = ParFunction::new(ssp, first_point, last_point, constraints, parameters, deg)?;
    let fail = |my_f: &ParFunction, par_error: Vector| GradientResult {
        value: MultiCurve::default(),
        done: false,
        par_error,
        av_error: 0.0,
        max_error3d: 0.0,
        max_error2d: 0.0,
        bfgs_iterations: None,
        bfgs_done: None,
        calls: my_f.calls,
    };
    if !my_f.value(parameters, &mut fval) {
        return Ok(fail(&my_f, par_error));
    }
    let mut scu = my_f.curve_value()?;
    let degc = scu.nb_poles() - 1;
    let n = (degc + 1) as usize;
    let mut coef3: Vec<Vec<[f64; 3]>> = Vec::new();
    for k in 1..=nb_p3d {
        let mut c = vec![[0.0; 3]; n];
        bsplclib::poles_coefficients(&scu.curve3(k), None, &mut c, None)?;
        coef3.push(c);
    }
    let mut coef2: Vec<Vec<[f64; 2]>> = Vec::new();
    for k in 1..=nb_p2d {
        let mut c = vec![[0.0; 2]; n];
        bsplclib::poles_coefficients(&scu.curve2(nb_p3d + k), None, &mut c, None)?;
        coef2.push(c);
    }
    let mut tab_p = vec![[0.0; 3]; nb_p3d as usize];
    let mut tab_p2d = vec![[0.0; 2]; nb_p2d as usize];
    for j in first_point + 1..=last_point - 1 {
        let mut uf = parameters[j];
        points_of(ssp, j, &mut tab_p, &mut tab_p2d);
        let mut fu = 0.0;
        let mut dfu = 0.0;
        for k in 0..nb_p3d as usize {
            let (pt, v1) = bsplclib::cache_d1::<3>(uf, degc, 0.0, 1.0, &coef3[k], None);
            let myv = [tab_p[k][0] - pt[0], tab_p[k][1] - pt[1], tab_p[k][2] - pt[2]];
            fu += myv[0] * v1[0] + myv[1] * v1[1] + myv[2] * v1[2];
            dfu += v1[0] * v1[0] + v1[1] * v1[1] + v1[2] * v1[2];
        }
        for k in 0..nb_p2d as usize {
            let (pt, v1) = bsplclib::cache_d1::<2>(uf, degc, 0.0, 1.0, &coef2[k], None);
            let myv = [tab_p2d[k][0] - pt[0], tab_p2d[k][1] - pt[1]];
            fu += myv[0] * v1[0] + myv[1] * v1[1];
            dfu += v1[0] * v1[0] + v1[1] * v1[1];
        }
        if dfu >= REAL_EPSILON {
            let mut du = fu / dfu;
            du = cmin(5.0e-02, du.abs()).copysign(du);
            uf += du;
            parameters[j] = uf;
        }
    }
    if !my_f.value(parameters, &mut fval) {
        return Ok(fail(&my_f, par_error));
    }
    let mut done = false;
    let (mut bfgs_iterations, mut bfgs_done) = (None, None);
    if my_f.max_error3d() <= tol3d && my_f.max_error2d() <= tol2d {
        done = true;
        scu = my_f.curve_value()?;
    } else if nb_iterations != 0 {
        let eps = 1.0e-07;
        let b = gradient_bfgs(&mut my_f, parameters, tol3d, tol2d, eps, nb_iterations);
        bfgs_done = Some(b.is_done());
        bfgs_iterations = b.nb_iterations().ok();
        parameters.assign(my_f.new_parameters());
        scu = my_f.curve_value()?;
    }
    let mut av_error = 0.0;
    for j in first_point..=last_point {
        for k in 1..=nb_p {
            par_error[j] = cmax(par_error[j], my_f.error(j, k));
        }
        av_error += par_error[j];
    }
    av_error /= (last_point - first_point + 1) as f64;
    let (m3, m2) = (my_f.max_error3d(), my_f.max_error2d());
    if m3 <= tol3d && m2 <= tol2d {
        done = true;
    }
    Ok(GradientResult { value: scu, done, par_error, av_error, max_error3d: m3, max_error2d: m2, bfgs_iterations, bfgs_done, calls: my_f.calls })
}

/// AppParCurves_BSpGradient. `lambdas` are the tangent lengths of the constructor that takes them (else they are
/// taken from a first least-squares fit when an end has a tangency constraint).
#[allow(clippy::too_many_arguments)]
pub fn bsp_gradient<L: MultiLineTool>(
    ssp: &L,
    first_point: i32,
    last_point: i32,
    constraints: &[ConstraintCouple],
    parameters: &mut Vector,
    knots: &[f64],
    mults: &[i32],
    deg: i32,
    tol3d: f64,
    tol2d: f64,
    nb_iterations: i32,
    lambdas: Option<(f64, f64)>,
) -> Result<GradientResult<MultiBSpCurve>> {
    let nb_p3d = ssp.nb_p3d();
    let nb_p2d = ssp.nb_p2d();
    let nb_p = nb_p3d + nb_p2d;
    let mut par_error = Vector::with_value(first_point, last_point, 0.0);
    let (mut mylambda1, mut mylambda2) = lambdas.unwrap_or((0.0, 0.0));
    let mut fval = 0.0;
    let nbpoles = -deg - 1 + mults.iter().sum::<i32>();
    let first_cons = constraint_at(constraints, first_point);
    let last_cons = constraint_at(constraints, last_point);
    let mut my_f = BSpParFunction::new(ssp, first_point, last_point, constraints, parameters, knots, mults, nbpoles)?;
    if first_cons >= Constraint::TangencyPoint || last_cons >= Constraint::TangencyPoint {
        if lambdas.is_none() {
            let thefitt = LeastSquare::new_bspline_with_parameters(ssp, knots, mults, first_point, last_point, first_cons, last_cons, parameters, nbpoles);
            if first_cons >= Constraint::TangencyPoint {
                mylambda1 = thefitt.first_lambda();
                my_f.set_first_lambda(mylambda1);
            }
            if last_cons >= Constraint::TangencyPoint {
                mylambda2 = thefitt.last_lambda();
                my_f.set_last_lambda(mylambda2);
            }
        } else {
            my_f.set_first_lambda(mylambda1);
            my_f.set_last_lambda(mylambda2);
        }
    }
    let _ = (mylambda1, mylambda2);
    my_f.value(parameters, &mut fval);
    let mut m3 = my_f.max_error3d();
    let mut m2 = my_f.max_error2d();
    let mut scu = my_f.curve_value()?;
    if m3 > tol3d || m2 > tol2d {
        let poles3: Vec<Vec<[f64; 3]>> = (1..=nb_p3d).map(|k| scu.curve.curve3(k)).collect();
        let poles2: Vec<Vec<[f64; 2]>> = (1..=nb_p2d).map(|k| scu.curve.curve2(nb_p3d + k)).collect();
        let lsq = my_f.least_square();
        let a = lsq.function_matrix()?.clone();
        let da = lsq.derivative_function_matrix()?.clone();
        let index = lsq.k_index().clone();
        let mut tab_p = vec![[0.0; 3]; nb_p3d as usize];
        let mut tab_p2d = vec![[0.0; 2]; nb_p2d as usize];
        for j in first_point + 1..=last_point - 1 {
            let mut uf = parameters[j];
            points_of(ssp, j, &mut tab_p, &mut tab_p2d);
            let mut fu = 0.0;
            let mut dfu = 0.0;
            let indexdeb = index[j] + 1;
            let indexfin = indexdeb + deg;
            for k in 0..nb_p3d as usize {
                let (mut a_, mut b_, mut c_, mut d_, mut e_, mut f_) = (0.0, 0.0, 0.0, 0.0, 0.0, 0.0);
                for l in indexdeb..=indexfin {
                    let pt = poles3[k][(l - 1) as usize];
                    let (aa, dd) = (a[(j, l)], da[(j, l)]);
                    a_ += aa * pt[0];
                    d_ += dd * pt[0];
                    b_ += aa * pt[1];
                    e_ += dd * pt[1];
                    c_ += aa * pt[2];
                    f_ += dd * pt[2];
                }
                let myv = [tab_p[k][0] - a_, tab_p[k][1] - b_, tab_p[k][2] - c_];
                fu += myv[0] * d_ + myv[1] * e_ + myv[2] * f_;
                dfu += d_ * d_ + e_ * e_ + f_ * f_;
            }
            for k in 0..nb_p2d as usize {
                let (mut a_, mut b_, mut d_, mut e_) = (0.0, 0.0, 0.0, 0.0);
                for l in indexdeb..=indexfin {
                    let pt = poles2[k][(l - 1) as usize];
                    let (aa, dd) = (a[(j, l)], da[(j, l)]);
                    a_ += aa * pt[0];
                    d_ += dd * pt[0];
                    b_ += aa * pt[1];
                    e_ += dd * pt[1];
                }
                let myv = [tab_p2d[k][0] - a_, tab_p2d[k][1] - b_];
                fu += myv[0] * d_ + myv[1] * e_;
                dfu += d_ * d_ + e_ * e_;
            }
            if dfu >= REAL_EPSILON {
                let mut du = fu / dfu;
                du = cmin(5.0e-02, du.abs()).copysign(du);
                uf += du;
                parameters[j] = uf;
            }
        }
        my_f.value(parameters, &mut fval);
        m3 = my_f.max_error3d();
        m2 = my_f.max_error2d();
    }
    let mut done = false;
    let (mut bfgs_iterations, mut bfgs_done) = (None, None);
    if m3 <= tol3d && m2 <= tol2d {
        done = true;
    } else if nb_iterations != 0 {
        let eps = 1.0e-07;
        let b = gradient_bfgs(&mut my_f, parameters, tol3d, tol2d, eps, nb_iterations);
        bfgs_done = Some(b.is_done());
        bfgs_iterations = b.nb_iterations().ok();
    }
    scu = my_f.curve_value()?;
    let mut av_error = 0.0;
    for j in first_point..=last_point {
        parameters[j] = my_f.new_parameters()[j];
        for k in 1..=nb_p {
            let e = my_f.error(j, k);
            par_error[j] = cmax(par_error[j], e);
        }
        av_error += par_error[j];
    }
    av_error /= (last_point - first_point + 1) as f64;
    let (m3, m2) = (my_f.max_error3d(), my_f.max_error2d());
    if m3 <= tol3d && m2 <= tol2d {
        done = true;
    }
    Ok(GradientResult { value: scu, done, par_error, av_error, max_error3d: m3, max_error2d: m2, bfgs_iterations, bfgs_done, calls: my_f.calls })
}
