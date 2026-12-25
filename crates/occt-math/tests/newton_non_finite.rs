//! math_NewtonMinimum on a function whose Hessian turns non-finite: the minimiser reports a
//! function error instead of indexing outside the eigenvalue vector (the panic seen at
//! minimum_nd.rs in a ball-end raster's Boolean).

use occt_math::*;

/// f(x, y) = x^2 + y^2 near the origin, but with a NaN or infinite Hessian once |x| > 0.5.
struct Spoilt(f64);

impl MultipleVarFunction for Spoilt {
    fn nb_variables(&self) -> i32 {
        2
    }
    fn value(&mut self, x: &Vector, f: &mut f64) -> bool {
        *f = x[1] * x[1] + x[2] * x[2];
        true
    }
}
impl MultipleVarFunctionWithGradient for Spoilt {
    fn gradient(&mut self, x: &Vector, g: &mut Vector) -> bool {
        g[1] = 2.0 * x[1];
        g[2] = 2.0 * x[2];
        true
    }
    fn values(&mut self, x: &Vector, f: &mut f64, g: &mut Vector) -> bool {
        self.value(x, f) && self.gradient(x, g)
    }
}
impl MultipleVarFunctionWithHessian for Spoilt {
    fn values_hessian(&mut self, x: &Vector, f: &mut f64, g: &mut Vector, h: &mut Matrix) -> bool {
        self.values(x, f, g);
        let d = if x[1].abs() > 0.5 { self.0 } else { 2.0 };
        h[(1, 1)] = d;
        h[(1, 2)] = 0.0;
        h[(2, 1)] = 0.0;
        h[(2, 2)] = d;
        true
    }
}

#[test]
fn non_finite_hessian_is_a_function_error() {
    for bad in [f64::NAN, f64::INFINITY] {
        let mut fun = Spoilt(bad);
        let mut nm = NewtonMinimum::new(&fun, 1e-7, 40, 1e-6, true);
        nm.perform(&mut fun, &Vector::from_slice(1, &[1.0, 1.0]));
        assert!(!nm.is_done());
        assert_eq!(nm.status(), Status::FunctionError);
    }
    // Where the Hessian is fine, the minimum is found as before.
    let mut fun = Spoilt(f64::NAN);
    let mut nm = NewtonMinimum::new(&fun, 1e-7, 40, 1e-6, true);
    nm.perform(&mut fun, &Vector::from_slice(1, &[0.25, 0.25]));
    assert!(nm.is_done());
}
