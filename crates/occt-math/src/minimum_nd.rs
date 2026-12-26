//! Multi-variable minimisation of OCCT 8.0.2 math: math_Powell (`math_Powell.cxx/.lxx`), math_BFGS
//! (`math_BFGS.cxx/.lxx`), math_FRPR (`math_FRPR.cxx/.lxx`), math_NewtonMinimum (`math_NewtonMinimum.cxx/.lxx`).

use crate::error::{not_done_if, Result, Status};
use crate::function::{Function, MultipleVarFunction, MultipleVarFunctionWithGradient, MultipleVarFunctionWithHessian};
use crate::linalg::{Gauss, Jacobi};
use crate::matrix::Matrix;
use crate::minimum1d::{BracketMinimum, BrentMinimum};
use crate::vector::Vector;

const PRECISION_INFINITE: f64 = 2.0e100;
const PRECISION_PCONFUSION: f64 = 1.0e-7 * 0.01;
const REAL_SMALL: f64 = f64::MIN_POSITIVE;

/// The line P0 + x Dir (DirFunctionBis / DirFunctionTer / BFGS DirFunction state).
struct Line {
    p0: Vector,
    dir: Vector,
    p: Vector,
}

impl Line {
    fn new(n: i32) -> Self {
        Line { p0: Vector::new(1, n), dir: Vector::new(1, n), p: Vector::new(1, n) }
    }
    fn initialize(&mut self, p0: &Vector, dir: &Vector) {
        self.p0.assign(p0);
        self.dir.assign(dir);
    }
}

/// f(P0 + x Dir) as a math_Function: `*P = *Dir; P->Multiply(x); P->Add(*P0); fval = 0; F->Value(*P, fval)`.
struct LineFn<'a, F: MultipleVarFunction + ?Sized> {
    l: &'a mut Line,
    f: &'a mut F,
}

impl<F: MultipleVarFunction + ?Sized> Function for LineFn<'_, F> {
    fn value(&mut self, x: f64, fval: &mut f64) -> bool {
        self.l.p.assign(&self.l.dir);
        self.l.p.multiply(x);
        self.l.p.add(&self.l.p0);
        *fval = 0.0;
        self.f.value(&self.l.p, fval)
    }
}

/// MinimizeDirection of math_Powell and math_FRPR: bracket from (0, 1), then Brent (TolX 1e-10).
fn minimize_direction_bracket<F: MultipleVarFunction + ?Sized>(
    p: &mut Vector,
    dir: &mut Vector,
    result: &mut f64,
    l: &mut Line,
    f: &mut F,
) -> bool {
    l.initialize(p, dir);
    let mut lf = LineFn { l, f };
    let bracket = BracketMinimum::with_function(&mut lf, 0.0, 1.0);
    if bracket.is_done() {
        let (ax, xx, bx) = bracket.values().unwrap();
        let mut sol = BrentMinimum::new(1.0e-10, 100, 1.0e-12);
        sol.perform(&mut lf, ax, xx, bx);
        if sol.is_done() {
            let scale = sol.location().unwrap();
            *result = sol.minimum().unwrap();
            dir.multiply(scale);
            p.add(dir);
            return true;
        }
    }
    false
}

/// math_Powell: direction set minimisation without derivatives.
#[derive(Clone, Debug)]
pub struct Powell {
    location: Vector,
    minimum: f64,
    previous_minimum: f64,
    xtol: f64,
    epsz: f64,
    done: bool,
    iter: i32,
    status: Status,
    directions: Matrix,
    state: i32,
    itermax: i32,
}

impl Powell {
    /// math_Powell(F, Tolerance, NbIterations = 200, ZEPS = 1e-12)
    pub fn new<F: MultipleVarFunction + ?Sized>(f: &F, tolerance: f64, nb_iterations: i32, zeps: f64) -> Self {
        let n = f.nb_variables();
        Powell {
            location: Vector::new(1, n),
            minimum: f64::MAX,
            previous_minimum: f64::MAX,
            xtol: tolerance,
            epsz: zeps,
            done: false,
            iter: 0,
            status: Status::NotBracketed,
            directions: Matrix::new(1, n, 1, n),
            state: 0,
            itermax: nb_iterations,
        }
    }
    fn is_solution_reached(&self) -> bool {
        2.0 * (self.previous_minimum - self.minimum).abs()
            <= self.xtol * (self.previous_minimum.abs() + self.minimum.abs() + self.epsz)
    }
    /// Perform(F, StartingPoint, StartingDirections)
    pub fn perform<F: MultipleVarFunction + ?Sized>(&mut self, f: &mut F, start: &Vector, start_dirs: &Matrix) {
        self.done = false;
        let n = self.location.length();
        let mut xit = Vector::new(1, n);
        let mut line = Line::new(n);
        let mut fptt = 0.0;
        self.location.assign(start);
        self.directions.assign(start_dirs);
        let mut pt = self.location.clone();
        self.iter = 1;
        while self.iter <= self.itermax {
            f.value(&self.location, &mut self.previous_minimum);
            let mut ibig = 0;
            let mut del = 0.0;
            for i in 1..=n {
                for j in 1..=n {
                    xit[j] = self.directions[(j, i)];
                }
                f.value(&self.location, &mut fptt);
                let good = minimize_direction_bracket(&mut self.location, &mut xit, &mut self.minimum, &mut line, f);
                if !good {
                    self.done = false;
                    self.status = Status::DirectionSearchError;
                    return;
                }
                if (fptt - self.minimum).abs() > del {
                    del = (fptt - self.minimum).abs();
                    ibig = i;
                }
            }
            if self.is_solution_reached() {
                self.state = f.get_state_number();
                self.done = true;
                self.status = Status::Ok;
                return;
            }
            if self.iter == self.itermax {
                self.done = false;
                self.status = Status::TooManyIterations;
                return;
            }
            let ptt = self.location.multiplied(2.0).subtracted(&pt);
            xit.assign(&self.location.subtracted(&pt));
            pt.assign(&self.location);
            f.value(&ptt, &mut fptt);
            if fptt < self.previous_minimum {
                let sqr = |a: f64| a * a;
                let t = 2.0
                    * (self.previous_minimum - 2.0 * self.minimum + fptt)
                    * sqr(self.previous_minimum - self.minimum - del)
                    - del * sqr(self.previous_minimum - fptt);
                if t < 0.0 {
                    let good =
                        minimize_direction_bracket(&mut self.location, &mut xit, &mut self.minimum, &mut line, f);
                    if !good {
                        self.done = false;
                        self.status = Status::FunctionError;
                        return;
                    }
                    for j in 1..=n {
                        self.directions[(j, ibig)] = xit[j];
                    }
                }
            }
            self.iter += 1;
        }
    }
    pub fn is_done(&self) -> bool {
        self.done
    }
    pub fn status(&self) -> Status {
        self.status
    }
    pub fn location(&self) -> Result<&Vector> {
        not_done_if(!self.done)?;
        Ok(&self.location)
    }
    pub fn minimum(&self) -> Result<f64> {
        not_done_if(!self.done)?;
        Ok(self.minimum)
    }
    pub fn nb_iterations(&self) -> Result<i32> {
        not_done_if(!self.done)?;
        Ok(self.iter)
    }
}

fn compute_init_scale(f0: f64, dir: &Vector, gr: &Vector, scale: &mut f64) -> bool {
    let dy1 = gr.dot(dir);
    if dy1.abs() < REAL_SMALL {
        return false;
    }
    let hnr1 = dir.norm2();
    let alfa = 0.7 * (-f0) / dy1;
    *scale = 0.015 / hnr1.sqrt();
    if *scale > alfa {
        *scale = alfa;
    }
    true
}

#[inline]
fn std_min(a: f64, b: f64) -> f64 {
    if b < a {
        b
    } else {
        a
    }
}
#[inline]
fn std_max(a: f64, b: f64) -> f64 {
    if a < b {
        b
    } else {
        a
    }
}

fn compute_min_max_scale(
    point: &Vector,
    dir: &Vector,
    left: &Vector,
    right: &Vector,
    min_scale: &mut f64,
    max_scale: &mut f64,
) -> bool {
    for idx in 1..=left.upper() {
        let l = left[idx] - point[idx];
        let r = right[idx] - point[idx];
        if dir[idx].abs() > REAL_SMALL {
            let ls = (l + PRECISION_PCONFUSION) / dir[idx];
            let rs = (r - PRECISION_PCONFUSION) / dir[idx];
            if l.abs() < PRECISION_PCONFUSION {
                *max_scale = std_min(*max_scale, std_max(0., rs));
                *min_scale = std_max(*min_scale, std_min(0., rs));
            } else if r.abs() < PRECISION_PCONFUSION {
                *max_scale = std_min(*max_scale, std_max(0., ls));
                *min_scale = std_max(*min_scale, std_min(0., ls));
            } else if l * r < 0. {
                *max_scale = std_min(*max_scale, std_max(ls, rs));
                *min_scale = std_max(*min_scale, std_min(ls, rs));
            } else {
                return false;
            }
        } else if l > PRECISION_PCONFUSION || r < -PRECISION_PCONFUSION {
            return false;
        }
    }
    true
}

#[allow(clippy::too_many_arguments)]
fn bfgs_minimize_direction<F: MultipleVarFunction + ?Sized>(
    p: &mut Vector,
    f0: f64,
    gr: &Vector,
    dir: &mut Vector,
    result: &mut f64,
    l: &mut Line,
    f: &mut F,
    is_bounds: bool,
    left: &Vector,
    right: &Vector,
) -> bool {
    let mut lambda = 0.0;
    if !compute_init_scale(f0, dir, gr, &mut lambda) {
        return false;
    }
    let mut min_lambda = -PRECISION_INFINITE;
    let mut max_lambda = PRECISION_INFINITE;
    if is_bounds {
        if !compute_min_max_scale(p, dir, left, right, &mut min_lambda, &mut max_lambda) {
            return false;
        }
        if min_lambda > -PRECISION_PCONFUSION && max_lambda < PRECISION_PCONFUSION {
            for idx in 1..=left.upper() {
                if ((p[idx] - right[idx]).abs() < PRECISION_PCONFUSION && dir[idx] > 0.0)
                    || ((p[idx] - left[idx]).abs() < PRECISION_PCONFUSION && dir[idx] < 0.0)
                {
                    dir[idx] = 0.0;
                }
            }
            if !compute_init_scale(f0, dir, gr, &mut lambda) {
                return false;
            }
            if !compute_min_max_scale(p, dir, left, right, &mut min_lambda, &mut max_lambda) {
                return false;
            }
        }
        lambda = std_min(lambda, max_lambda);
        lambda = std_max(lambda, min_lambda);
    }
    l.initialize(p, dir);
    let mut lf = LineFn { l, f };
    let mut f1 = 0.0;
    if !lf.value(lambda, &mut f1) {
        return false;
    }
    let mut bracket = BracketMinimum::new(0.0, lambda);
    if is_bounds {
        bracket.set_limits(min_lambda, max_lambda);
    }
    bracket.set_fa(f0);
    bracket.set_fb(f1);
    bracket.perform(&mut lf);
    if bracket.is_done() {
        let (ax, xx, bx) = bracket.values().unwrap();
        let (_fax, fxx, _fbx) = bracket.function_values().unwrap();
        let mut sol = BrentMinimum::with_fbx(1.0e-03, fxx, 100, 1.0e-08);
        sol.perform(&mut lf, ax, xx, bx);
        if sol.is_done() {
            let scale = sol.location().unwrap();
            *result = sol.minimum().unwrap();
            dir.multiply(scale);
            p.add(dir);
            return true;
        }
    } else if is_bounds {
        let (mut fmin, mut fmax) = (0.0, 0.0);
        if !lf.value(min_lambda, &mut fmin) {
            return false;
        }
        if !lf.value(max_lambda, &mut fmax) {
            return false;
        }
        let best;
        if fmin < fmax {
            best = min_lambda;
            *result = fmin;
        } else {
            best = max_lambda;
            *result = fmax;
        }
        dir.multiply(best);
        p.add(dir);
        return true;
    }
    false
}

/// math_BFGS: quasi-Newton (Broyden-Fletcher-Goldfarb-Shanno) minimisation, optionally bounded.
#[derive(Clone, Debug)]
pub struct Bfgs {
    status: Status,
    location: Vector,
    gradient: Vector,
    previous_minimum: f64,
    minimum: f64,
    xtol: f64,
    epsz: f64,
    nbiter: i32,
    is_bounds: bool,
    left: Vector,
    right: Vector,
    done: bool,
    itermax: i32,
}

impl Bfgs {
    /// math_BFGS(NbVariables, Tolerance = 1e-8, NbIterations = 200, ZEPS = 1e-12)
    pub fn new(nb_variables: i32, tolerance: f64, nb_iterations: i32, zeps: f64) -> Self {
        Bfgs {
            status: Status::Ok,
            location: Vector::new(1, nb_variables),
            gradient: Vector::new(1, nb_variables),
            previous_minimum: 0.,
            minimum: 0.,
            xtol: tolerance,
            epsz: zeps,
            nbiter: 0,
            is_bounds: false,
            left: Vector::with_value(1, nb_variables, 0.0),
            right: Vector::with_value(1, nb_variables, 0.0),
            done: false,
            itermax: nb_iterations,
        }
    }
    pub fn set_boundary(&mut self, left: &Vector, right: &Vector) {
        self.left.assign(left);
        self.right.assign(right);
        self.is_bounds = true;
    }
    /// The default IsSolutionReached.
    pub fn default_is_solution_reached(&self) -> bool {
        2.0 * (self.minimum - self.previous_minimum).abs()
            <= self.xtol * (self.minimum.abs() + self.previous_minimum.abs() + self.epsz)
    }
    /// Perform(F, StartingPoint)
    pub fn perform<F: MultipleVarFunctionWithGradient + ?Sized>(&mut self, f: &mut F, start: &Vector) {
        self.perform_with(f, start, |s, _| s.default_is_solution_reached())
    }
    /// Perform with an overridden IsSolutionReached (OCCT subclasses override the virtual; AppDef does).
    pub fn perform_with<F, R>(&mut self, f: &mut F, start: &Vector, mut reached: R)
    where
        F: MultipleVarFunctionWithGradient + ?Sized,
        R: FnMut(&Bfgs, &mut F) -> bool,
    {
        let n = self.location.length();
        let mut xi = Vector::new(1, n);
        let mut dg = Vector::new(1, n);
        let mut hdg = Vector::new(1, n);
        let mut hessin = Matrix::with_value(1, n, 1, n, 0.0);
        let mut line = Line::new(n);
        self.location.assign(start);
        if !f.values(&self.location, &mut self.previous_minimum, &mut self.gradient) {
            self.done = false;
            self.status = Status::FunctionError;
            return;
        }
        for i in 1..=n {
            hessin[(i, i)] = 1.0;
            xi[i] = -self.gradient[i];
        }
        self.nbiter = 1;
        while self.nbiter <= self.itermax {
            self.minimum = self.previous_minimum;
            let f0 = self.minimum;
            let mut m = self.minimum;
            let is_good = bfgs_minimize_direction(
                &mut self.location,
                f0,
                &self.gradient,
                &mut xi,
                &mut m,
                &mut line,
                f,
                self.is_bounds,
                &self.left,
                &self.right,
            );
            self.minimum = m;
            if reached(self, f) {
                self.done = true;
                self.status = Status::Ok;
                return;
            }
            if !is_good {
                self.done = false;
                self.status = Status::DirectionSearchError;
                return;
            }
            self.previous_minimum = self.minimum;
            dg.assign(&self.gradient);
            if !f.values(&self.location, &mut self.minimum, &mut self.gradient) {
                self.done = false;
                self.status = Status::FunctionError;
                return;
            }
            for i in 1..=n {
                dg[i] = self.gradient[i] - dg[i];
            }
            for i in 1..=n {
                hdg[i] = 0.0;
                for j in 1..=n {
                    hdg[i] += hessin[(i, j)] * dg[j];
                }
            }
            let mut fac = 0.0;
            let mut fae = 0.0;
            for i in 1..=n {
                fac += dg[i] * xi[i];
                fae += dg[i] * hdg[i];
            }
            fac = 1.0 / fac;
            let fad = 1.0 / fae;
            for i in 1..=n {
                dg[i] = fac * xi[i] - fad * hdg[i];
            }
            for i in 1..=n {
                for j in 1..=n {
                    hessin[(i, j)] += fac * xi[i] * xi[j] - fad * hdg[i] * hdg[j] + fae * dg[i] * dg[j];
                }
            }
            for i in 1..=n {
                xi[i] = 0.0;
                for j in 1..=n {
                    xi[i] -= hessin[(i, j)] * self.gradient[j];
                }
            }
            self.nbiter += 1;
        }
        self.done = false;
        self.status = Status::TooManyIterations;
    }
    pub fn is_done(&self) -> bool {
        self.done
    }
    pub fn status(&self) -> Status {
        self.status
    }
    pub fn location(&self) -> Result<&Vector> {
        not_done_if(!self.done)?;
        Ok(&self.location)
    }
    pub fn minimum(&self) -> Result<f64> {
        not_done_if(!self.done)?;
        Ok(self.minimum)
    }
    pub fn gradient(&self) -> Result<&Vector> {
        not_done_if(!self.done)?;
        Ok(&self.gradient)
    }
    pub fn nb_iterations(&self) -> Result<i32> {
        not_done_if(!self.done)?;
        Ok(self.nbiter)
    }
    /// Current values for a custom IsSolutionReached.
    pub fn current_minimum(&self) -> f64 {
        self.minimum
    }
    pub fn current_previous_minimum(&self) -> f64 {
        self.previous_minimum
    }
    pub fn current_location(&self) -> &Vector {
        &self.location
    }
}

/// math_FRPR: Fletcher-Reeves-Polak-Ribiere conjugate gradients.
#[derive(Clone, Debug)]
pub struct Frpr {
    location: Vector,
    gradient: Vector,
    minimum: f64,
    previous_minimum: f64,
    xtol: f64,
    epsz: f64,
    done: bool,
    iter: i32,
    state: i32,
    status: Status,
    itermax: i32,
}

impl Frpr {
    /// math_FRPR(F, Tolerance, NbIterations = 200, ZEPS = 1e-12)
    pub fn new<F: MultipleVarFunctionWithGradient + ?Sized>(f: &F, tolerance: f64, nb_iterations: i32, zeps: f64) -> Self {
        let n = f.nb_variables();
        Frpr {
            location: Vector::new(1, n),
            gradient: Vector::new(1, n),
            minimum: 0.0,
            previous_minimum: 0.0,
            xtol: tolerance,
            epsz: zeps,
            done: false,
            iter: 0,
            state: 0,
            status: Status::NotBracketed,
            itermax: nb_iterations,
        }
    }
    fn is_solution_reached(&self) -> bool {
        2.0 * (self.minimum - self.previous_minimum).abs()
            <= self.xtol * (self.minimum.abs() + self.previous_minimum.abs() + self.epsz)
    }
    pub fn perform<F: MultipleVarFunctionWithGradient + ?Sized>(&mut self, f: &mut F, start: &Vector) {
        let n = self.location.length();
        let mut line = Line::new(n);
        self.location.assign(start);
        if !f.values(&self.location, &mut self.previous_minimum, &mut self.gradient) {
            self.done = false;
            self.status = Status::FunctionError;
            return;
        }
        let mut g = self.gradient.opposite();
        let mut h = g.clone();
        self.gradient.assign(&g);
        for its in 1..=self.itermax {
            self.iter = its;
            let is_good =
                minimize_direction_bracket(&mut self.location, &mut self.gradient, &mut self.minimum, &mut line, f);
            if self.is_solution_reached() {
                self.done = true;
                self.state = f.get_state_number();
                self.status = Status::Ok;
                return;
            }
            if !is_good {
                self.done = false;
                self.status = Status::DirectionSearchError;
                return;
            }
            if !f.values(&self.location, &mut self.previous_minimum, &mut self.gradient) {
                self.done = false;
                self.status = Status::FunctionError;
                return;
            }
            let mut dgg = 0.0;
            let mut gg = 0.0;
            for j in 1..=n {
                gg += g[j] * g[j];
                dgg += (self.gradient[j] + g[j]) * self.gradient[j];
            }
            if gg == 0.0 {
                self.done = false;
                self.status = Status::FunctionError;
                return;
            }
            let gam = dgg / gg;
            g.assign(&self.gradient.opposite());
            self.gradient.assign(&g.added(&h.multiplied(gam)));
            h.assign(&self.gradient);
        }
        self.done = false;
        self.status = Status::TooManyIterations;
    }
    pub fn is_done(&self) -> bool {
        self.done
    }
    pub fn status(&self) -> Status {
        self.status
    }
    pub fn location(&self) -> Result<&Vector> {
        not_done_if(!self.done)?;
        Ok(&self.location)
    }
    pub fn minimum(&self) -> Result<f64> {
        not_done_if(!self.done)?;
        Ok(self.minimum)
    }
    pub fn gradient(&self) -> Result<&Vector> {
        not_done_if(!self.done)?;
        Ok(&self.gradient)
    }
    pub fn nb_iterations(&self) -> Result<i32> {
        not_done_if(!self.done)?;
        Ok(self.iter)
    }
}

/// math_NewtonMinimum: Newton steps on the Hessian (convexified when needed), with step reduction and bounds.
#[derive(Clone, Debug)]
pub struct NewtonMinimum {
    status: Status,
    location: Vector,
    gradient: Vector,
    step: Vector,
    hessian: Matrix,
    previous_minimum: f64,
    minimum: f64,
    min_eigen_value: f64,
    xtol: f64,
    ctol: f64,
    nbiter: i32,
    no_convex_treatment: bool,
    convex: bool,
    is_bounds: bool,
    left: Vector,
    right: Vector,
    done: bool,
    itermax: i32,
}

impl NewtonMinimum {
    /// math_NewtonMinimum(F, Tolerance = 1e-7, NbIterations = 40, Convexity = 1e-6, WithSingularity = true)
    pub fn new<F: MultipleVarFunctionWithHessian + ?Sized>(
        f: &F,
        tolerance: f64,
        nb_iterations: i32,
        convexity: f64,
        with_singularity: bool,
    ) -> Self {
        let n = f.nb_variables();
        NewtonMinimum {
            status: Status::NotBracketed,
            location: Vector::new(1, n),
            gradient: Vector::new(1, n),
            step: Vector::with_value(1, n, 10.0 * tolerance),
            hessian: Matrix::new(1, n, 1, n),
            previous_minimum: 0.0,
            minimum: 0.0,
            min_eigen_value: 0.0,
            xtol: tolerance,
            ctol: convexity,
            nbiter: 0,
            no_convex_treatment: with_singularity,
            convex: true,
            is_bounds: false,
            left: Vector::with_value(1, n, 0.0),
            right: Vector::with_value(1, n, 0.0),
            done: false,
            itermax: nb_iterations,
        }
    }
    pub fn set_boundary(&mut self, left: &Vector, right: &Vector) {
        self.left.assign(left);
        self.right.assign(right);
        self.is_bounds = true;
    }
    /// The default IsConverged: the step or the relative decrease is below the tolerance.
    pub fn is_converged(&self) -> bool {
        (self.step.norm() <= self.xtol)
            || ((self.minimum - self.previous_minimum).abs() <= self.xtol * self.previous_minimum.abs())
    }
    pub fn perform<F: MultipleVarFunctionWithHessian + ?Sized>(&mut self, f: &mut F, start: &Vector) {
        self.perform_with(f, start, |s| s.is_converged())
    }
    /// Perform with an overridden IsConverged (FairCurve_Newton overrides the virtual in OCCT).
    pub fn perform_with<F, C>(&mut self, f: &mut F, start: &Vector, mut converged: C)
    where
        F: MultipleVarFunctionWithHessian + ?Sized,
        C: FnMut(&NewtonMinimum) -> bool,
    {
        let n = f.nb_variables();
        let mut pts = [Vector::new(1, n), Vector::new(1, n)];
        pts[0].assign(start);
        let mut prec = 0usize;
        let mut ok = true;
        let mut nb_conv = 0;
        let mut vprec = 0.0;
        let mut vitere = 0.0;
        self.done = true;
        self.status = Status::Ok;
        self.nbiter = 0;
        while ok && nb_conv < 2 {
            self.nbiter += 1;
            let suiv = 1 - prec;
            ok = f.values_hessian(&pts[prec], &mut vprec, &mut self.gradient, &mut self.hessian);
            if !ok {
                self.done = false;
                self.status = Status::FunctionError;
                return;
            }
            if self.nbiter == 1 {
                self.previous_minimum = vprec;
                self.minimum = vprec;
            }
            let vp = Jacobi::new(&self.hessian).expect("square Hessian");
            if !vp.is_done() {
                self.done = false;
                self.status = Status::FunctionError;
                return;
            }
            let values = vp.values().unwrap();
            // A Hessian with a NaN or infinite entry has no smallest eigenvalue (`Min` finds no index, where
            // OCCT reads out of range): the function failed there, as a false `values_hessian` would say.
            if values.as_slice().iter().any(|v| !v.is_finite()) {
                self.done = false;
                self.status = Status::FunctionError;
                return;
            }
            self.min_eigen_value = values[values.min()];
            if self.min_eigen_value < self.ctol {
                self.convex = false;
                if self.no_convex_treatment && self.min_eigen_value.abs() > self.ctol {
                    let delta = self.ctol + 0.1 * self.min_eigen_value.abs() - self.min_eigen_value;
                    for ii in 1..=self.gradient.length() {
                        self.hessian[(ii, ii)] += delta;
                    }
                } else {
                    self.done = false;
                    self.status = Status::FunctionError;
                    return;
                }
            }
            let lu = Gauss::new(&self.hessian, self.ctol / 100.).expect("square Hessian");
            if !lu.is_done() {
                self.done = false;
                self.status = Status::DirectionSearchError;
                return;
            }
            lu.solve(&self.gradient, &mut self.step).unwrap();
            if self.is_bounds {
                let next = pts[prec].subtracted(&self.step);
                pts[suiv].assign(&next);
                let mut mult = f64::MAX;
                for idx in 1..=self.left.upper() {
                    let abs_step = self.step[idx].abs();
                    if abs_step < REAL_SMALL {
                        continue;
                    }
                    if pts[suiv][idx] < self.left[idx] {
                        let v = (pts[prec][idx] - self.left[idx]).abs() / abs_step;
                        mult = std_min(v, mult);
                    }
                    if pts[suiv][idx] > self.right[idx] {
                        let v = (pts[prec][idx] - self.right[idx]).abs() / abs_step;
                        mult = std_min(v, mult);
                    }
                }
                if mult != f64::MAX {
                    if mult > PRECISION_PCONFUSION {
                        self.step.multiply(mult);
                    } else {
                        for idx in 1..=self.left.upper() {
                            if ((pts[prec][idx] - self.right[idx]).abs() < PRECISION_PCONFUSION && self.step[idx] < 0.0)
                                || ((pts[prec][idx] - self.left[idx]).abs() < PRECISION_PCONFUSION
                                    && self.step[idx] > 0.0)
                            {
                                self.step[idx] = 0.0;
                            }
                        }
                    }
                }
            }
            loop {
                let next = pts[prec].subtracted(&self.step);
                pts[suiv].assign(&next);
                let has_problem = !f.value(&pts[suiv], &mut self.minimum);
                if has_problem {
                    self.step.divide(2.0).unwrap();
                } else {
                    break;
                }
            }
            if converged(self) {
                nb_conv += 1;
            } else {
                nb_conv = 0;
            }
            vitere = self.minimum;
            self.minimum = self.previous_minimum;
            let mut nreduction = 0;
            while vitere > vprec && nreduction < 10 {
                self.step.multiply(0.4);
                let next = pts[prec].subtracted(&self.step);
                pts[suiv].assign(&next);
                f.value(&pts[suiv], &mut vitere);
                nreduction += 1;
            }
            if vitere <= vprec {
                prec = suiv;
                self.previous_minimum = vprec;
                self.minimum = vitere;
                ok = self.nbiter < self.itermax;
                if !ok && nb_conv < 2 {
                    self.status = Status::TooManyIterations;
                }
            } else {
                ok = false;
                self.status = Status::DirectionSearchError;
            }
        }
        let _ = vitere;
        self.location.assign(&pts[prec]);
    }
    pub fn is_done(&self) -> bool {
        self.done
    }
    pub fn status(&self) -> Status {
        self.status
    }
    pub fn is_convex(&self) -> bool {
        self.convex
    }
    /// State for a custom IsConverged: the last Newton step, the tolerance and the last two minima.
    pub fn current_step(&self) -> &Vector {
        &self.step
    }
    pub fn tolerance(&self) -> f64 {
        self.xtol
    }
    pub fn current_minimum(&self) -> f64 {
        self.minimum
    }
    pub fn current_previous_minimum(&self) -> f64 {
        self.previous_minimum
    }
    pub fn location(&self) -> Result<&Vector> {
        not_done_if(!self.done)?;
        Ok(&self.location)
    }
    pub fn minimum(&self) -> Result<f64> {
        not_done_if(!self.done)?;
        Ok(self.minimum)
    }
    pub fn gradient(&self) -> Result<&Vector> {
        not_done_if(!self.done)?;
        Ok(&self.gradient)
    }
    pub fn nb_iterations(&self) -> Result<i32> {
        not_done_if(!self.done)?;
        Ok(self.nbiter)
    }
}
