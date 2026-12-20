//! math_NewtonFunctionSetRoot (OCCT 8.0.2 `math_NewtonFunctionSetRoot.cxx/.lxx`): plain Newton for square
//! systems with LU (TINY = 1e-30) and clamping to bounds.

use crate::error::{not_done_if, Result};
use crate::function::FunctionSetWithDerivatives;
use crate::matrix::Matrix;
use crate::recipes;
use crate::vector::{IntegerVector, Vector};

#[derive(Clone, Debug)]
pub struct NewtonFunctionSetRoot {
    tol_x: Vector,
    tol_f: f64,
    indx: IntegerVector,
    scratch: Vector,
    sol: Vector,
    delta_x: Vector,
    f_values: Vector,
    jacobian: Matrix,
    done: bool,
    state: i32,
    iter: i32,
    itermax: i32,
}

impl NewtonFunctionSetRoot {
    /// math_NewtonFunctionSetRoot(F, FTolerance, NbIterations = 100): X tolerances via `set_tolerance`.
    pub fn new<F: FunctionSetWithDerivatives + ?Sized>(f: &F, f_tolerance: f64, nb_iterations: i32) -> Self {
        let n = f.nb_variables();
        NewtonFunctionSetRoot {
            tol_x: Vector::new(1, n),
            tol_f: f_tolerance,
            indx: IntegerVector::new(1, n),
            scratch: Vector::new(1, n),
            sol: Vector::new(1, n),
            delta_x: Vector::new(1, n),
            f_values: Vector::new(1, n),
            jacobian: Matrix::new(1, n, 1, n),
            done: false,
            state: 0,
            iter: 0,
            itermax: nb_iterations,
        }
    }
    /// math_NewtonFunctionSetRoot(F, XTolerance, FTolerance, NbIterations = 100)
    pub fn with_tolerance<F: FunctionSetWithDerivatives + ?Sized>(
        f: &F,
        x_tolerance: &Vector,
        f_tolerance: f64,
        nb_iterations: i32,
    ) -> Self {
        let mut s = Self::new(f, f_tolerance, nb_iterations);
        s.set_tolerance(x_tolerance);
        s
    }
    pub fn set_tolerance(&mut self, x_tol: &Vector) {
        for i in 1..=self.tol_x.length() {
            self.tol_x[i] = x_tol[i];
        }
    }
    fn is_solution_reached(&self) -> bool {
        for i in self.delta_x.lower()..=self.delta_x.upper() {
            if self.delta_x[i].abs() > self.tol_x[i] || self.f_values[i].abs() > self.tol_f {
                return false;
            }
        }
        true
    }
    pub fn perform<F: FunctionSetWithDerivatives + ?Sized>(&mut self, f: &mut F, start: &Vector) {
        let n = f.nb_variables();
        let inf = Vector::with_value(1, n, -f64::MAX);
        let sup = Vector::with_value(1, n, f64::MAX);
        self.perform_bounded(f, start, &inf, &sup);
    }
    pub fn perform_bounded<F: FunctionSetWithDerivatives + ?Sized>(
        &mut self,
        f: &mut F,
        start: &Vector,
        inf: &Vector,
        sup: &Vector,
    ) {
        let mut d = 0.0;
        self.done = false;
        self.sol.assign(start);
        if !f.values(&self.sol, &mut self.f_values, &mut self.jacobian) {
            return;
        }
        self.iter = 1;
        while self.iter <= self.itermax {
            for k in 1..=self.delta_x.length() {
                self.delta_x[k] = -self.f_values[k];
            }
            let err = recipes::lu_decompose_vv(&mut self.jacobian, &mut self.indx, &mut d, &mut self.scratch, 1.0e-30);
            if err != 0 {
                return;
            }
            recipes::lu_solve(&self.jacobian, &self.indx, &mut self.delta_x);
            for i in 1..=self.sol.length() {
                self.sol[i] += self.delta_x[i];
                if self.sol[i] <= inf[i] {
                    self.sol[i] = inf[i];
                }
                if self.sol[i] >= sup[i] {
                    self.sol[i] = sup[i];
                }
            }
            if !f.values(&self.sol, &mut self.f_values, &mut self.jacobian) {
                return;
            }
            if self.is_solution_reached() {
                self.state = f.get_state_number();
                self.done = true;
                return;
            }
            self.iter += 1;
        }
    }
    pub fn is_done(&self) -> bool {
        self.done
    }
    pub fn root(&self) -> Result<&Vector> {
        not_done_if(!self.done)?;
        Ok(&self.sol)
    }
    pub fn derivative(&self) -> Result<&Matrix> {
        not_done_if(!self.done)?;
        Ok(&self.jacobian)
    }
    pub fn function_set_errors(&self) -> Result<&Vector> {
        not_done_if(!self.done)?;
        Ok(&self.delta_x)
    }
    pub fn nb_iterations(&self) -> Result<i32> {
        not_done_if(!self.done)?;
        Ok(self.iter)
    }
    pub fn state_number(&self) -> Result<i32> {
        not_done_if(!self.done)?;
        Ok(self.state)
    }
}
