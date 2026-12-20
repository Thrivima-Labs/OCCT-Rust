//! The function framework of OCCT 8.0.2 math as traits: math_Function, math_FunctionWithDerivative,
//! math_MultipleVarFunction, math_MultipleVarFunctionWithGradient, math_MultipleVarFunctionWithHessian,
//! math_FunctionSet, math_FunctionSetWithDerivatives.
//!
//! The signatures keep OCCT's `bool Value(X, double& F)` shape: the result goes to an out-parameter and the
//! return value says whether the evaluation succeeded. Solvers rely on exactly when outputs are written (OCCT
//! sometimes reads them after a failed call), so this is not wrapped into `Option`.
//! `get_state_number` is called by the solvers at the same points as OCCT; callers (extrema) use it to record
//! solutions, so it takes `&mut self`.

use crate::matrix::Matrix;
use crate::vector::Vector;

/// math_Function: f(x).
pub trait Function {
    fn value(&mut self, x: f64, f: &mut f64) -> bool;
    fn get_state_number(&mut self) -> i32 {
        0
    }
}

/// math_FunctionWithDerivative: f(x) and f'(x).
pub trait FunctionWithDerivative: Function {
    fn derivative(&mut self, x: f64, d: &mut f64) -> bool;
    fn values(&mut self, x: f64, f: &mut f64, d: &mut f64) -> bool;
}

/// math_MultipleVarFunction: f(X), X in R^n.
pub trait MultipleVarFunction {
    fn nb_variables(&self) -> i32;
    fn value(&mut self, x: &Vector, f: &mut f64) -> bool;
    fn get_state_number(&mut self) -> i32 {
        0
    }
}

/// math_MultipleVarFunctionWithGradient
pub trait MultipleVarFunctionWithGradient: MultipleVarFunction {
    fn gradient(&mut self, x: &Vector, g: &mut Vector) -> bool;
    fn values(&mut self, x: &Vector, f: &mut f64, g: &mut Vector) -> bool;
}

/// math_MultipleVarFunctionWithHessian (`Values(X, F, G, H)` is `values_hessian`).
pub trait MultipleVarFunctionWithHessian: MultipleVarFunctionWithGradient {
    fn values_hessian(&mut self, x: &Vector, f: &mut f64, g: &mut Vector, h: &mut Matrix) -> bool;
}

/// math_FunctionSet: F(X), X in R^n, F in R^m.
pub trait FunctionSet {
    fn nb_variables(&self) -> i32;
    fn nb_equations(&self) -> i32;
    fn value(&mut self, x: &Vector, f: &mut Vector) -> bool;
    fn get_state_number(&mut self) -> i32 {
        0
    }
}

/// math_FunctionSetWithDerivatives: F(X) and its Jacobian.
pub trait FunctionSetWithDerivatives: FunctionSet {
    fn derivatives(&mut self, x: &Vector, d: &mut Matrix) -> bool;
    fn values(&mut self, x: &Vector, f: &mut Vector, d: &mut Matrix) -> bool;
}

impl<T: Function + ?Sized> Function for &mut T {
    fn value(&mut self, x: f64, f: &mut f64) -> bool {
        (**self).value(x, f)
    }
    fn get_state_number(&mut self) -> i32 {
        (**self).get_state_number()
    }
}
