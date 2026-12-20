//! OCCT exceptions that became `Result` errors: same conditions as the C++ `*_Raise_if` checks.

use occt_math::*;

#[test]
fn exceptions_become_errors() {
    let rect = Matrix::new(1, 2, 1, 3);
    assert_eq!(Gauss::new(&rect, 1e-20).err(), Some(Error::NotSquare)); // math_NotSquare
    assert_eq!(Crout::new(&rect, 1e-20).err(), Some(Error::NotSquare));
    assert_eq!(Jacobi::new(&rect).err(), Some(Error::NotSquare));
    let mut r2 = rect.clone();
    assert_eq!(r2.set_diag(1.0), Err(Error::NotSquare));
    assert_eq!(r2.transpose(), Err(Error::NotSquare));
    assert_eq!(rect.inverse().err(), Some(Error::NotSquare));
    // Singular matrix: math_Gauss is not done; Inverse() raises math_SingularMatrix.
    let sing = Matrix::from_rows(1, 1, 2, 2, &[1.0, 2.0, 2.0, 4.0]);
    let g = Gauss::new(&sing, 1e-20).unwrap();
    assert!(!g.is_done());
    let mut x = Vector::new(1, 2);
    assert_eq!(g.solve(&Vector::new(1, 2), &mut x), Err(Error::NotDone)); // StdFail_NotDone
    assert_eq!(sing.inverse().err(), Some(Error::SingularMatrix));
    // Standard_DivideByZero below RealEpsilon, Standard_NullValue for a null norm.
    assert_eq!(Vector::new(1, 3).divided(0.0).err(), Some(Error::DivideByZero));
    assert_eq!(Matrix::new(1, 2, 1, 2).divided(1e-300).err(), Some(Error::DivideByZero));
    assert_eq!(Vector::new(1, 3).normalized().err(), Some(Error::NullValue));
    // Standard_RangeError / StdFail_InfiniteSolutions on the polynomial and trigonometric roots.
    let p = DirectPolynomialRoots::quadratic(1.0, 0.0, -1.0);
    assert_eq!(p.value(3), Err(Error::Range));
    assert!(DirectPolynomialRoots::linear(0.0, 0.0).infinite_roots());
    let t = TrigonometricFunctionRoots::new(0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0);
    assert_eq!(t.nb_solutions(), Err(Error::InfiniteSolutions));
    // math_GaussSetIntegration: Standard_NotImplemented beyond one variable.
    struct Two;
    impl FunctionSet for Two {
        fn nb_variables(&self) -> i32 {
            2
        }
        fn nb_equations(&self) -> i32 {
            1
        }
        fn value(&mut self, _x: &Vector, f: &mut Vector) -> bool {
            f[1] = 0.0;
            true
        }
    }
    let lo = Vector::new(1, 2);
    let ord = IntegerVector::with_value(1, 2, 4);
    assert_eq!(GaussSetIntegration::new(&mut Two, &lo, &lo, &ord).err(), Some(Error::NotImplemented));
}
