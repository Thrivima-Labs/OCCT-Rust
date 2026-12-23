# occt-math: OCCT 8.0.2 TKMath/math in Rust

Status: the requested scope is ported, plus math_TrigonometricFunctionRoots, math_Recipes' skyline solver
(DACTCL) and the Gauss/Kronrod rule generators. All **310,629** golden values from **3,511** cases are
**bit-identical** to OCCT 8.0.2 (worst 0 ulps; every test asserts a budget of 0). The iterative solvers record how
many times they call each function entry point (Value / Derivative / Values / Hessian / GetStateNumber), and those
counts agree too, so the iteration paths are OCCT's and not only their end points.

```sh
make -C oracle bin/math_linalg bin/math_roots bin/math_min bin/math_integ bin/math_trig   # then oracle/bin/<name> > goldens/<name>.json
cargo test --release -p occt-math                                                         # compares with the goldens
make -C oracle bin/math_bench && oracle/bin/math_bench                                    # OCCT timings
cargo run --release -p occt-math --example bench                                          # Rust timings, same inputs and checksums
```

The crate has no dependencies (occt-testkit and serde_json for tests only), no `unsafe`, and `cargo clippy
--all-targets` reports 0 warnings.

## Ported files

| OCCT 8.0.2 (src/FoundationClasses/TKMath/math) | Rust |
|---|---|
| math_VectorBase.hxx/.lxx, math_Vector.hxx, math_IntegerVector.hxx | `vector::{Vector, IntegerVector}` |
| math_Matrix.hxx/.lxx/.cxx, math_DoubleTab.hxx | `matrix::Matrix` |
| (small-buffer storage of VectorBase / DoubleTab) | `buf::Buf` (private) |
| math_Recipes.hxx/.cxx (LU_Decompose, LU_Solve, LU_Invert, SVD_Decompose, SVD_Solve, Jacobi + EigenSort, DACTCL_Decompose, DACTCL_Solve) | `recipes` |
| math_Gauss, math_GaussLeastSquare, math_SVD, math_Householder, math_Jacobi, math_Crout | `linalg::{Gauss, GaussLeastSquare, Svd, Householder, Jacobi, Crout}` |
| math_EigenValuesSearcher | `eigen::EigenValuesSearcher` |
| math_Function, math_FunctionWithDerivative, math_MultipleVarFunction(WithGradient/WithHessian), math_FunctionSet, math_FunctionSetWithDerivatives | traits in `function` |
| math_DirectPolynomialRoots | `poly::DirectPolynomialRoots` (+ `epsilon`, OCCT's `Epsilon(x)`) |
| math_BracketedRoot, math_BissecNewton, math_NewtonFunctionRoot, math_FunctionRoot | `roots1d` |
| math_FunctionRoots (the active MATH_FUNCTIONROOTS_NEWCODE path) | `function_roots::FunctionRoots` |
| math_FunctionSetRoot | `function_set_root::FunctionSetRoot` |
| math_NewtonFunctionSetRoot | `newton_set::NewtonFunctionSetRoot` |
| math_BracketMinimum, math_BrentMinimum | `minimum1d` |
| math_Powell, math_BFGS, math_FRPR, math_NewtonMinimum | `minimum_nd::{Powell, Bfgs, Frpr, NewtonMinimum}` |
| math_TrigonometricFunctionRoots, math_TrigonometricEquationFunction | `trig` |
| math.hxx/.cxx (GaussPoints, GaussWeights, OrderedGaussPointsAndWeights, the 61-order tables), math_Kronrod.cxx (KronrodPointsAndWeights, tables to 123 points) | `integration` + `tables` (literals copied verbatim by a script) |
| math_ComputeGaussPointsAndWeights, math_ComputeKronrodPointsAndWeights, math_ValueAndWeight | `integration::{ComputeGaussPointsAndWeights, ComputeKronrodPointsAndWeights}` |
| math_GaussSingleIntegration, math_GaussMultipleIntegration, math_GaussSetIntegration, math_KronrodSingleIntegration (incl. the public static GKRule) | `integration` |
| math_Status, math_NotSquare, math_SingularMatrix, StdFail_* / Standard_* used here | `error::{Error, Status}` |

Each module starts with a comment naming its OCCT sources. Names are OCCT's in snake_case; overloads get a suffix
(`Householder::new_vec/new/new_block`, `Matrix::set_mul` for `Multiply(Left, Right)`, `multiply_mat` for
`Multiply(Right)`, `set_outer` for `Multiply(Vector, Vector)`, `Vector::set_vec_mat` / `set_mat_vec` /
`set_tmat_vec` / `set_vec_tmat` for the four product forms). Lower bounds are arbitrary as in OCCT, and `assign`
keeps the destination's bounds like OCCT's `operator=`.

Virtual hooks that OCCT subclasses override are closures: `Bfgs::perform_with` (IsSolutionReached; overridden by
AppDef, BRepApprox, GeomInt) and `NewtonMinimum::perform_with` (IsConverged; FairCurve_Newton), with accessors
for the state those overrides read.

## Not ported

- math_PSO, math_PSOParticlesPool, math_GlobOptMin, math_BullardGenerator (global optimisation; not in scope).
- math_FunctionAllRoots, math_FunctionSample, math_Uzawa.
- The arithmetic of math_IntegerVector beyond storage and indexing (Norm, Add, Multiply... on integer vectors).
- IsSolutionReached overrides for FunctionSetRoot, NewtonFunctionSetRoot, BissecNewton, BrentMinimum, Powell
  and FRPR (nothing in OCCT 8.0.2 overrides them; the defaults are ported).
- `Dump`, `operator<<`, the `Message_ProgressRange` argument of math_Gauss.
- math_FunctionRoots' disabled `OLDCODE` branch.

## Tests

| Golden (oracle) | Cases | Values | What |
|---|---|---|---|
| math_linalg | 416 | 209,922 | vector and matrix arithmetic with lower bounds 1, 0, -2, 5 and heap sizes; Gauss, SVD (solve, pseudo-inverse), Crout, Jacobi, Householder (vector, matrix, block), GaussLeastSquare on well-conditioned, graded Hilbert-like, near-singular (1e-13 off) and exactly singular matrices of order 1..20; rectangular SVD / least squares; DACTCL on full and random profiles; EigenValuesSearcher on tridiagonals up to order 69, some with all-equal diagonals |
| math_roots | 933 | 32,373 | 613 polynomials: random coefficients over 13 decades, quadruple, triple, double, close (1e-8, 1e-6) and complex roots, zero leading or constant terms, all-zero, 1e-300 / 1e300 coefficients; 320 runs of FunctionRoot (free, bounded), BissecNewton, BracketedRoot, NewtonFunctionRoot (free, bounded), FunctionRoots (with state numbers), BracketMinimum (free, limited), BrentMinimum (both constructors) on 8 functions incl. a double root and a pair of roots 2e-5 apart |
| math_min | 496 | 33,757 | FunctionSetRoot (free, bounded, stop-on-divergence) and NewtonFunctionSetRoot on square, over- and under-determined systems, including systems without roots and starts 30 away; Powell, BFGS (free, bounded), FRPR, NewtonMinimum (free, bounded, no singularity treatment) on Rosenbrock in 2..5 variables, a shifted quadratic, Himmelblau and a non-convex double well |
| math_integ | 466 | 28,387 | Gauss tables 1..61, ordered tables to 128 (computed above 61), Kronrod 1..130, 151, 201, 255 (computed above 123; even or < 3 refused), the Gauss and Kronrod generators for n = 1..19 and 20..69 step 7; Gauss single (fixed and with tolerance), multiple (1..3 variables), set, Kronrod (fixed and adaptive, incl. computed 131-point rules) on 6 functions incl. sqrt\|x\| and the Runge function |
| math_trig | 1200 | 6,190 | TrigonometricFunctionRoots on random and degenerate coefficient patterns (each special branch, a root at pi, tangential roots, constant), infinite, half-infinite and finite ranges, with the 2- and 3-coefficient constructors |

`tests/errors.rs` checks that OCCT's exceptions become `Err` under the same conditions (NotSquare, SingularMatrix,
NotDone, DivideByZero, NullValue, Range, InfiniteSolutions, NotImplemented). 7 test binaries, all pass.

## Agreement

310,629 values compared, 310,629 bit-identical (100%), worst 0 ulps. No non-zero budget was needed. What it took:

- OCCT's exact operation order everywhere, including `(s1 + s2) + (s3 + s4)` partial sums in `Norm2`, Gauss-Kronrod
  accumulation order, `pow(2, e)` scaling in the polynomial solver (`powf`, never `powi`), and OCCT's literal
  constants (1.618034, 0.3819660, 0.61803399...).
- The same libm: Rust's `sin`, `cos`, `exp`, `ln`, `atan`, `asin`, `acos`, `sqrt` call the glibc that OCCT uses.
- The oracle is built without FMA contraction (`-ffp-contract=off`), like Rust.
- GetStateNumber is called exactly where OCCT calls it (FunctionRoots records it per root).

Most systems of the kernel have two or three unknowns. Their LU and SVD run on arrays of fixed size, and
`math_FunctionSetRoot` solves them without building a `math_Gauss` or `math_SVD`; the operations and their order are
the same.

Where OCCT has bugs, the port reproduces what OCCT does, and the tests prove it:

- `math_Vector::Invert` loops to `(Lower + Length) >> 1`: the midpoint only for Lower = 1. Other bounds swap too
  few pairs (none at all for Lower = 5 and short vectors) or run out of the vector (OCCT throws; `Err(Range)` here after the same swaps).
- `math_Matrix::SetDiag` and `Transpose` index `(I, I)` / rebase the columns before looping. NCollection_Array2 only
  checks the flat offset, so with LowerRow != LowerCol they write a shifted band that wraps across rows and throw
  once the offset leaves the storage. Reproduced with the same partial writes, the exception as `Err(Range)`.
- `math_Householder(A, B: Matrix)` gives Q the column bounds of A and indexes it from 1: out of range (a segfault in
  the oracle) unless A.LowerCol() == 1. The port rebases Q to 1, which equals OCCT wherever OCCT works; the golden
  uses a copy of A at column 1.
- `math_Crout` writes only the lower triangle of its inverse and leaves the upper one uninitialised (the oracle
  read heap garbage there for n >= 10). The port zero-fills; the golden compares the lower triangle.
- `math_Matrix::Multiply(Vector, Vector)` indexes both vectors with the matrix bounds (OCCT reads out of range
  otherwise; the port panics). The golden gives them those bounds.
- `math_NewtonFunctionSetRoot::StateNumber()` and `math_NewtonMinimum::IsConvex()` are declared but not defined in
  OCCT 8.0.2 (link errors). Both exist in the port; they are not golden-tested.
- `math_BrentMinimum::Perform` does not reset Done; `math_FunctionSetRoot` keeps a dead store of `ambda2`;
  KronrodSingleIntegration's adaptive loop would index interval 0 if every error were exactly 0 (the port stops
  there instead). Kept or noted in the code.

The OCCT 8.0.2 library is built with `-DNo_Exception`, so `Raise_if` checks in its `.cxx` files are compiled out;
the port returns `Err` under the conditions of a checked build. Dimension mismatches in plain arithmetic
(`Standard_DimensionError` on Add, Multiply...) panic, as indexing out of range does.

## Benchmarks

Release builds, single thread, best of 5 runs (each run 256 inputs times the repetitions), the minimum over three
alternating runs of each binary. The machine was shared with other agents building at the same time, so single
numbers wander by up to 30%; ratios near 1 are within noise. Checksums printed by both binaries are identical.

| Operation | OCCT ns/op | Rust ns/op | Rust / OCCT |
|---|---|---|---|
| gauss_solve_3x3 (math_Gauss + Solve) | 99.8 | 132.9 | 1.33 |
| gauss_solve_6x6 | 213.9 | 222.5 | 1.04 |
| gauss_solve_20x20 | 1937.4 | 2103.9 | 1.09 |
| svd_solve_6x6 (math_SVD + Solve) | 2283.0 | 2760.5 | 1.21 |
| quartic_roots (math_DirectPolynomialRoots, 4 real roots) | 271.3 | 277.7 | 1.02 |
| brent_minimum | 374.7 | 356.5 | 0.95 |
| function_set_root_2x2 (math_FunctionSetRoot) | 1676.6 | 1972.0 | 1.18 |
| newton_set_root_2x2 (math_NewtonFunctionSetRoot) | 501.1 | 472.6 | 0.94 |
| gauss_integration_10 (math_GaussSingleIntegration, order 10) | 116.9 | 126.4 | 1.08 |
| kronrod_adaptive_15 (math_KronrodSingleIntegration, 15 points, tol 1e-12) | 1564.3 | 1442.7 | 0.92 |

What was tried: the LU kernels run 0-based over iterators (no bounds checks in the inner loops), the small-buffer
sizes were tuned (vectors keep 16 items inline, matrices 36 doubles: up to 6 x 6; OCCT keeps 32 and 64 but leaves
them uninitialised, while safe Rust zero-fills them, so smaller buffers won), and Gauss builds its LU in place.
Results: gauss 3x3 went from 163 to about 125 ns, 6x6 from 307 to 215 ns.

Where the time goes in the remaining gaps:
- Small solves (3x3) pay for moving and zero-filling value types: a `Gauss` is 432 bytes, and building the input
  matrix, two vectors and the solver costs about 35 ns of copies that C++ constructs in place. A caller that reuses
  buffers (`lu_decompose_slice` / `lu_solve_slice` on its own arrays) avoids all of it: a 3x3 LU is then 25 ns.
- SVD keeps OCCT's column-wise loops on row-major storage with bounds checks; restructuring them without changing
  the operation order is possible but not done.
- FunctionSetRoot allocates the same work vectors and matrices per call as OCCT (14 vectors, 2 matrices) and
  zero-fills them.

## Gaps and next steps

- No divergence (`IsDivergent() == true`) occurred in the FunctionSetRoot goldens even with rootless systems and
  far starts; that branch is ported but not proven.
- Speed: SVD inner loops, and constructors that skip zero-filling where OCCT leaves memory uninitialised (would
  need `MaybeUninit`, i.e. `unsafe`, not justified yet).
- The global optimisers (PSO, GlobOptMin) and FunctionAllRoots, used by Extrema and some approximations, are the
  next candidates.
