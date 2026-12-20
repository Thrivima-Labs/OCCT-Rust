//! One-dimensional root finders of OCCT 8.0.2 math: math_BracketedRoot (`math_BracketedRoot.cxx`),
//! math_BissecNewton (`math_BissecNewton.cxx/.lxx`), math_NewtonFunctionRoot (`math_NewtonFunctionRoot.cxx`),
//! math_FunctionRoot (`math_FunctionRoot.cxx`, Newton through math_FunctionSetRoot).

use crate::error::{not_done_if, Result, Status};
use crate::function::{Function, FunctionSet, FunctionSetWithDerivatives, FunctionWithDerivative};
use crate::function_set_root::FunctionSetRoot;
use crate::matrix::Matrix;
use crate::vector::Vector;

/// math_BracketedRoot: Brent's root finding on a sign-changing bracket.
#[derive(Clone, Debug)]
pub struct BracketedRoot {
    done: bool,
    root: f64,
    error: f64,
    nb_iter: i32,
}

impl BracketedRoot {
    /// math_BracketedRoot(F, Bound1, Bound2, Tolerance, NbIterations = 100, ZEPS = 1e-12)
    pub fn new<F: Function + ?Sized>(
        f: &mut F,
        bound1: f64,
        bound2: f64,
        tolerance: f64,
        nb_iterations: i32,
        zeps: f64,
    ) -> Self {
        let mut fa = 0.0;
        let (mut c, mut d, mut e) = (0.0f64, 0.0f64, 0.0f64);
        let mut a = bound1;
        let mut root = bound2;
        let mut err = 0.0;
        f.value(a, &mut fa);
        f.value(root, &mut err);
        let mut s = BracketedRoot { done: false, root, error: err, nb_iter: 0 };
        if fa * err > 0. {
            s.done = false;
            return s;
        }
        let mut fc = err;
        let mut nb_iter = 1;
        while nb_iter <= nb_iterations {
            if err * fc > 0. {
                c = a;
                fc = fa;
                d = root - a;
                e = d;
            }
            if fc.abs() < fa.abs() {
                a = root;
                root = c;
                c = a;
                fa = err;
                err = fc;
                fc = fa;
            }
            let tol1 = 2. * zeps * root.abs() + 0.5 * tolerance;
            let xm = 0.5 * (c - root);
            if xm.abs() <= tol1 || err == 0. {
                return BracketedRoot { done: true, root, error: err, nb_iter };
            }
            if e.abs() >= tol1 && fa.abs() > err.abs() {
                let s_ = err / fa;
                let (mut p, mut q);
                if a == c {
                    p = 2. * xm * s_;
                    q = 1. - s_;
                } else {
                    q = fa / fc;
                    let r = err / fc;
                    p = s_ * (2. * xm * q * (q - r) - (root - a) * (r - 1.));
                    q = (q - 1.) * (r - 1.) * (s_ - 1.);
                }
                if p > 0. {
                    q = -q;
                }
                p = p.abs();
                let min1 = 3. * xm * q - (tol1 * q).abs();
                let min2 = (e * q).abs();
                if 2. * p < (if min1 < min2 { min1 } else { min2 }) {
                    e = d;
                    d = p / q;
                } else {
                    d = xm;
                    e = d;
                }
            } else {
                d = xm;
                e = d;
            }
            a = root;
            fa = err;
            if d.abs() > tol1 {
                root += d;
            } else {
                root += if xm > 0. { tol1.abs() } else { -tol1.abs() };
            }
            f.value(root, &mut err);
            nb_iter += 1;
        }
        BracketedRoot { done: false, root, error: err, nb_iter }
    }
    pub fn is_done(&self) -> bool {
        self.done
    }
    pub fn root(&self) -> Result<f64> {
        not_done_if(!self.done)?;
        Ok(self.root)
    }
    /// Value(): f at the root.
    pub fn value(&self) -> Result<f64> {
        not_done_if(!self.done)?;
        Ok(self.error)
    }
    pub fn nb_iterations(&self) -> Result<i32> {
        not_done_if(!self.done)?;
        Ok(self.nb_iter)
    }
}

/// math_BissecNewton: Newton safeguarded by bisection on a bracket.
#[derive(Clone, Debug)]
pub struct BissecNewton {
    status: Status,
    xtol: f64,
    x: f64,
    dx: f64,
    f: f64,
    df: f64,
    done: bool,
}

impl BissecNewton {
    pub fn new(x_tolerance: f64) -> Self {
        BissecNewton { status: Status::NotBracketed, xtol: x_tolerance, x: 0., dx: 0., f: 0., df: 0., done: false }
    }
    /// Perform(F, Bound1, Bound2, NbIterations = 100)
    pub fn perform<F: FunctionWithDerivative + ?Sized>(&mut self, func: &mut F, b1: f64, b2: f64, nb_iterations: i32) {
        let (mut fl, mut fh) = (0.0, 0.0);
        if !func.values(b1, &mut fl, &mut self.df) {
            self.done = false;
            self.status = Status::FunctionError;
            return;
        }
        if !func.values(b2, &mut fh, &mut self.df) {
            self.done = false;
            self.status = Status::FunctionError;
            return;
        }
        let ftol = f64::EPSILON;
        if fl * fh > ftol * ftol {
            self.done = false;
            self.status = Status::NotBracketed;
            return;
        }
        let (mut xl, mut xh);
        if fl < -ftol || (fl < ftol && fh < -ftol) {
            xl = b1;
            xh = b2;
        } else {
            xl = b2;
            xh = b1;
        }
        self.x = 0.5 * (b1 + b2);
        let mut dxold = (b2 - b1).abs();
        self.dx = dxold;
        if !func.values(self.x, &mut self.f, &mut self.df) {
            self.done = false;
            self.status = Status::FunctionError;
            return;
        }
        for _ in 1..=nb_iterations {
            let (x, f, df) = (self.x, self.f, self.df);
            if (((x - xh) * df - f) * ((x - xl) * df - f) >= 0.0) || ((2.0 * f).abs() > (dxold * df).abs()) {
                dxold = self.dx;
                self.dx = 0.5 * (xh - xl);
                self.x = xl + self.dx;
                if self.dx.abs() < self.xtol {
                    self.status = Status::Ok;
                    self.done = true;
                    return;
                }
            } else {
                dxold = self.dx;
                self.dx = f / df;
                let temp = self.x;
                self.x -= self.dx;
                if temp == self.x {
                    self.status = Status::Ok;
                    self.done = true;
                    return;
                }
            }
            // IsSolutionReached
            if self.dx.abs() <= self.xtol {
                self.status = Status::Ok;
                self.done = true;
                return;
            }
            if !func.values(self.x, &mut self.f, &mut self.df) {
                self.done = false;
                self.status = Status::FunctionError;
                return;
            }
            if self.f < 0.0 {
                xl = self.x;
            } else if self.f > 0.0 {
                xh = self.x;
            } else {
                self.status = Status::Ok;
                self.done = true;
                return;
            }
        }
        self.status = Status::TooManyIterations;
        self.done = false;
    }
    pub fn is_done(&self) -> bool {
        self.done
    }
    pub fn status(&self) -> Status {
        self.status
    }
    pub fn root(&self) -> Result<f64> {
        not_done_if(!self.done)?;
        Ok(self.x)
    }
    pub fn derivative(&self) -> Result<f64> {
        not_done_if(!self.done)?;
        Ok(self.df)
    }
    pub fn value(&self) -> Result<f64> {
        not_done_if(!self.done)?;
        Ok(self.f)
    }
}

/// math_NewtonFunctionRoot: plain Newton with optional clamping to [A, B].
#[derive(Clone, Debug)]
pub struct NewtonFunctionRoot {
    done: bool,
    x: f64,
    fx: f64,
    dfx: f64,
    it: i32,
    eps_x: f64,
    eps_f: f64,
    binf: f64,
    bsup: f64,
    itermax: i32,
}

impl NewtonFunctionRoot {
    /// math_NewtonFunctionRoot(A, B, EpsX, EpsF, NbIterations = 100): set up, `perform` later.
    pub fn with_bounds(a: f64, b: f64, eps_x: f64, eps_f: f64, nb_iterations: i32) -> Self {
        NewtonFunctionRoot {
            done: false,
            x: f64::MAX,
            fx: f64::MAX,
            dfx: 0.,
            it: 0,
            eps_x,
            eps_f,
            binf: a,
            bsup: b,
            itermax: nb_iterations,
        }
    }
    /// math_NewtonFunctionRoot(F, Guess, EpsX, EpsF, A, B, NbIterations = 100)
    #[allow(clippy::too_many_arguments)]
    pub fn new_bounded<F: FunctionWithDerivative + ?Sized>(
        f: &mut F,
        guess: f64,
        eps_x: f64,
        eps_f: f64,
        a: f64,
        b: f64,
        nb_iterations: i32,
    ) -> Self {
        let mut s = Self::with_bounds(a, b, eps_x, eps_f, nb_iterations);
        s.perform(f, guess);
        s
    }
    /// math_NewtonFunctionRoot(F, Guess, EpsX, EpsF, NbIterations = 100)
    pub fn new<F: FunctionWithDerivative + ?Sized>(
        f: &mut F,
        guess: f64,
        eps_x: f64,
        eps_f: f64,
        nb_iterations: i32,
    ) -> Self {
        let mut s = Self::with_bounds(-f64::MAX, f64::MAX, eps_x, eps_f, nb_iterations);
        s.perform(f, guess);
        s
    }
    pub fn perform<F: FunctionWithDerivative + ?Sized>(&mut self, f: &mut F, guess: f64) {
        let mut best_x = self.x;
        let mut best_fx = f64::MAX;
        let (aa, bb) = if self.binf < self.bsup { (self.binf, self.bsup) } else { (self.bsup, self.binf) };
        let mut dx = f64::MAX;
        self.fx = f64::MAX;
        self.x = guess;
        self.it = 1;
        while self.it <= self.itermax && (dx.abs() > self.eps_x || self.fx.abs() > self.eps_f) {
            let ok = f.values(self.x, &mut self.fx, &mut self.dfx);
            let mut abs_fx = self.fx;
            if abs_fx < 0.0 {
                abs_fx = -abs_fx;
            }
            if abs_fx < best_fx {
                best_fx = abs_fx;
                best_x = self.x;
            }
            if ok {
                if self.dfx == 0. {
                    self.done = false;
                    self.it = self.itermax + 1;
                } else {
                    dx = self.fx / self.dfx;
                    self.x -= dx;
                    if self.x <= aa {
                        self.x = aa;
                    }
                    if self.x >= bb {
                        self.x = bb;
                    }
                    self.it += 1;
                }
            } else {
                self.done = false;
                self.it = self.itermax + 1;
            }
        }
        self.x = best_x;
        self.done = self.it <= self.itermax;
    }
    pub fn is_done(&self) -> bool {
        self.done
    }
    pub fn root(&self) -> Result<f64> {
        not_done_if(!self.done)?;
        Ok(self.x)
    }
    pub fn derivative(&self) -> Result<f64> {
        not_done_if(!self.done)?;
        Ok(self.dfx)
    }
    pub fn value(&self) -> Result<f64> {
        not_done_if(!self.done)?;
        Ok(self.fx)
    }
    pub fn nb_iterations(&self) -> Result<i32> {
        not_done_if(!self.done)?;
        Ok(self.it)
    }
}

/// math_MyFunctionSetWithDerivatives: a 1-variable function seen as a set of 1 equation.
struct OneVarSet<'a, F: FunctionWithDerivative + ?Sized> {
    f: &'a mut F,
}

impl<F: FunctionWithDerivative + ?Sized> FunctionSet for OneVarSet<'_, F> {
    fn nb_variables(&self) -> i32 {
        1
    }
    fn nb_equations(&self) -> i32 {
        1
    }
    fn value(&mut self, x: &Vector, fs: &mut Vector) -> bool {
        let x1 = x[1];
        self.f.value(x1, &mut fs[1])
    }
}

impl<F: FunctionWithDerivative + ?Sized> FunctionSetWithDerivatives for OneVarSet<'_, F> {
    fn derivatives(&mut self, x: &Vector, d: &mut Matrix) -> bool {
        self.f.derivative(x[1], &mut d[(1, 1)])
    }
    fn values(&mut self, x: &Vector, f: &mut Vector, d: &mut Matrix) -> bool {
        self.f.values(x[1], &mut f[1], &mut d[(1, 1)])
    }
}

/// math_FunctionRoot: Newton (with gradient fallback and bound handling) via math_FunctionSetRoot.
#[derive(Clone, Debug)]
pub struct FunctionRoot {
    done: bool,
    root: f64,
    error: f64,
    derivative: f64,
    nb_iter: i32,
}

impl FunctionRoot {
    /// math_FunctionRoot(F, Guess, Tolerance, NbIterations = 100)
    pub fn new<F: FunctionWithDerivative + ?Sized>(f: &mut F, guess: f64, tolerance: f64, nb_iterations: i32) -> Self {
        Self::run(f, guess, tolerance, None, nb_iterations)
    }
    /// math_FunctionRoot(F, Guess, Tolerance, A, B, NbIterations = 100)
    pub fn new_bounded<F: FunctionWithDerivative + ?Sized>(
        f: &mut F,
        guess: f64,
        tolerance: f64,
        a: f64,
        b: f64,
        nb_iterations: i32,
    ) -> Self {
        Self::run(f, guess, tolerance, Some((a, b)), nb_iterations)
    }
    fn run<F: FunctionWithDerivative + ?Sized>(
        f: &mut F,
        guess: f64,
        tolerance: f64,
        bounds: Option<(f64, f64)>,
        nb_iterations: i32,
    ) -> Self {
        let v = Vector::with_value(1, 1, guess);
        let tol = Vector::with_value(1, 1, tolerance);
        let mut res = FunctionRoot { done: false, root: 0., error: 0., derivative: 0., nb_iter: 0 };
        {
            let mut ff = OneVarSet { f: &mut *f };
            let mut sol = FunctionSetRoot::with_tolerance(&ff, &tol, nb_iterations);
            match bounds {
                None => sol.perform(&mut ff, &v, false),
                Some((a, b)) => {
                    let aa = Vector::with_value(1, 1, a);
                    let bb = Vector::with_value(1, 1, b);
                    sol.perform_bounded(&mut ff, &v, &aa, &bb, false)
                }
            }
            res.done = sol.is_done();
            if res.done {
                res.nb_iter = sol.nb_iterations().unwrap();
                ff.f.get_state_number();
                res.root = sol.root().unwrap()[1];
                res.derivative = sol.derivative().unwrap()[(1, 1)];
            }
        }
        if res.done {
            f.value(res.root, &mut res.error);
        }
        res
    }
    pub fn is_done(&self) -> bool {
        self.done
    }
    pub fn root(&self) -> Result<f64> {
        not_done_if(!self.done)?;
        Ok(self.root)
    }
    pub fn derivative(&self) -> Result<f64> {
        not_done_if(!self.done)?;
        Ok(self.derivative)
    }
    pub fn value(&self) -> Result<f64> {
        not_done_if(!self.done)?;
        Ok(self.error)
    }
    pub fn nb_iterations(&self) -> Result<i32> {
        not_done_if(!self.done)?;
        Ok(self.nb_iter)
    }
}
