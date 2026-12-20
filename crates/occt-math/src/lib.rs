//! Port of OCCT 8.0.2 `TKMath/math` (FoundationClasses/TKMath/math): the numerical core that extrema,
//! intersections, projections and mass properties are built on.
//!
//! - [`Vector`], [`IntegerVector`], [`Matrix`]: OCCT's arbitrary lower bounds, small-buffer storage.
//! - Linear algebra: [`Gauss`], [`GaussLeastSquare`], [`Svd`], [`Householder`], [`Jacobi`], [`Crout`],
//!   [`EigenValuesSearcher`], and the kernels in [`recipes`].
//! - Function traits ([`function`]) and solvers: [`DirectPolynomialRoots`], [`FunctionRoot`],
//!   [`FunctionRoots`], [`BissecNewton`], [`BracketedRoot`], [`NewtonFunctionRoot`], [`FunctionSetRoot`],
//!   [`NewtonFunctionSetRoot`], [`BracketMinimum`], [`BrentMinimum`], [`Powell`], [`Bfgs`], [`Frpr`],
//!   [`NewtonMinimum`], [`TrigonometricFunctionRoots`].
//! - Integration: Gauss/Kronrod tables and [`GaussSingleIntegration`], [`GaussMultipleIntegration`],
//!   [`GaussSetIntegration`], [`KronrodSingleIntegration`].
//!
//! Every algorithm keeps OCCT's operation order, so results match OCCT bit for bit (see docs/occt-math.md).

// Index loops mirror OCCT's 1-based loops; constants such as 1.618034 are OCCT's literals, not std's.
#![allow(clippy::needless_range_loop, clippy::explicit_counter_loop, clippy::approx_constant)]

mod buf;
pub mod eigen;
pub mod error;
pub mod function;
pub mod function_roots;
pub mod function_set_root;
pub mod integration;
pub mod linalg;
pub mod matrix;
pub mod minimum1d;
pub mod minimum_nd;
pub mod newton_set;
pub mod poly;
pub mod recipes;
pub mod roots1d;
mod tables;
pub mod trig;
pub mod vector;

pub use eigen::EigenValuesSearcher;
pub use error::{Error, Result, Status};
pub use function::{
    Function, FunctionSet, FunctionSetWithDerivatives, FunctionWithDerivative, MultipleVarFunction,
    MultipleVarFunctionWithGradient, MultipleVarFunctionWithHessian,
};
pub use function_roots::FunctionRoots;
pub use function_set_root::FunctionSetRoot;
pub use integration::{
    gauss_points, gauss_points_max, gauss_weights, kronrod_points_and_weights, kronrod_points_max,
    ordered_gauss_points_and_weights, ComputeGaussPointsAndWeights, ComputeKronrodPointsAndWeights,
    GaussMultipleIntegration, GaussSetIntegration, GaussSingleIntegration, KronrodSingleIntegration,
};
pub use linalg::{Crout, Gauss, GaussLeastSquare, Householder, Jacobi, Svd};
pub use matrix::Matrix;
pub use minimum1d::{BracketMinimum, BrentMinimum};
pub use minimum_nd::{Bfgs, Frpr, NewtonMinimum, Powell};
pub use newton_set::NewtonFunctionSetRoot;
pub use poly::{epsilon, DirectPolynomialRoots};
pub use roots1d::{BissecNewton, BracketedRoot, FunctionRoot, NewtonFunctionRoot};
pub use trig::{TrigonometricEquationFunction, TrigonometricFunctionRoots};
pub use vector::{IntegerVector, Vector};
