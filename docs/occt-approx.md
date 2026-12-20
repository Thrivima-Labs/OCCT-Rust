# occt-approx: AppParCurves, AppDef, Approx_BSplComputeLine, GeomAPI interpolation and point fitting

`crates/occt-approx` ports OCCT 8.0.2's curve fitting through points: the AppParCurves building blocks (multi
points and curves, Bernstein and B-spline basis matrices, the least-squares solver, the parameter-optimising
functions and their BFGS runs), AppDef's MultiLine and line tool, Approx_BSplComputeLine (AppDef_BSplineCompute:
the degree/knot growth loop), Approx_ComputeLine (AppDef_Compute: cut into Bezier pieces) with
Approx_MCurvesToBSpCurve, GeomAPI/Geom2dAPI_Interpolate, GeomAPI/Geom2dAPI_PointsToBSpline and
GeomAPI_PointsToBSplineSurface. Every result is checked against OCCT 8.0.2 itself: **976,772 values, all
bit-identical (0 ulps)**, plus 54,134 integers (degrees,
multiplicities, pole and parameter counts, flags, BFGS iteration and call counts) all equal. **BFGS iteration
counts agree in 273/273 runs and objective call counts in 508/508**; 1,009 OCCT failures (throws and IsDone
false) are matched by `Err` / not done. The five oracles run clean under AddressSanitizer and their output
equals the goldens.

## Design notes

- OCCT's generic `.gxx` files are ported once and made generic over the line tool: `MultiLineTool` (trait) stands
  for the `MLine`/`ToolLine` template parameters, `MultiLine` + its impl is AppDef_MultiLine + AppDef_MyLineTool.
  The least-squares class serves the Bezier and the B-spline instantiations (`LeastSquare::new*`), as in OCCT.
- 3D and 2D points travel together as in AppParCurves_MultiPoint: `MultiPoint { p3: Vec<[f64;3]>, p2:
  Vec<[f64;2]> }`, 2D curve indices following the 3D ones.
- `Interpolator<const D>` and `points_to_bspline::approximate::<D>` cover the GeomAPI (D = 3) and Geom2dAPI (D = 2)
  classes with one body; `GeomApiInterpolate` / `Geom2dApiInterpolate` wrap it with gp types.
- BFGS comes from occt-math (`Bfgs::perform_with`); the Gradient classes supply OCCT's stopping test
  (`IsSolutionReached` of AppParCurves_Gradient_BFGS) as the closure, so iteration counts match.
- `BSplComputeLine` records each Compute attempt in `trace` (knots, degree, method, done, tolerances): not part of
  OCCT's interface; the tests do not compare it, it is there to debug the growth loop.

## OCCT files → Rust modules

| OCCT 8.0.2 | Rust |
|---|---|
| AppParCurves.cxx (BernsteinMatrix, Bernstein, SecondDerivativeBernstein, SplineFunction), AppParCurves_Constraint, _ConstraintCouple, _MultiPoint, _MultiCurve, _MultiBSpCurve | `app_par_curves.rs` |
| AppParCurves_LeastSquare.gxx (Bezier and B-spline, every constructor and Perform form: plain, tangents, curvatures, lambdas; Error, ErrorGradient, Distance, FunctionMatrix, DerivativeFunctionMatrix, KIndex, Poles, …) | `least_square.rs` (`LeastSquare`) |
| AppParCurves_Function.gxx, AppParCurves_BSpFunction.gxx | `gradient.rs` (`ParFunction`, `BSpParFunction`) |
| AppParCurves_Gradient.gxx, AppParCurves_BSpGradient.gxx, AppParCurves_Gradient_BFGS.gxx, AppParCurves_BSpGradient_BFGS.gxx | `gradient.rs` (`gradient`, `bsp_gradient`, `gradient_bfgs`) |
| AppDef_MultiLine, AppDef_MultiPointConstraint, AppDef_MyLineTool, Approx_Status | `line_tool.rs` |
| Approx_BSplComputeLine.gxx (AppDef_BSplineCompute: every setter, Perform with and without cutting, Compute, FindRealConstraints, Interpol, SearchFirstLambda/SearchLastLambda, TangencyVector, …) | `bspl_compute_line.rs` (`BSplComputeLine`) |
| Approx_ComputeLine.gxx (AppDef_Compute: every constructor and setter, Perform with and without cutting, including the PointsAdded/MakeMLBetween/MakeMLOneMorePoint branches other line tools use; Compute, ComputeCurve, CheckMultiCurve, First/LastTangencyVector, SearchFirst/LastLambda, Parameters) | `compute_line.rs` (`ComputeLine`) |
| Approx_MCurvesToBSpCurve (Perform; through occt-convert's CompBezierCurves(2d)ToBSplineCurve and BSplCLib::IncreaseDegree) | `compute_line.rs` (`mcurves_to_bspcurve`, `ComputeLine::spline_value`) |
| GeomAPI_PointsToBSpline, Geom2dAPI_PointsToBSpline (ParType and Params forms; Geom2dAPI's YValues form) | `points_to_bspline.rs` |
| GeomAPI_PointsToBSplineSurface (Init with ParType and periodic, Interpolate, Init and Interpolate of Z grids; BuildParameters, BuildPeriodicTangent) | `points_to_bspline_surface.rs` |
| GeomAPI_Interpolate, Geom2dAPI_Interpolate (periodic or not, given parameters, tangents at all/some points, scaling) | `interpolate.rs` |
| PLib::EvalLagrange (needed by Interpolate, not in occt-bspl) | `plib_ext.rs` (private) |

## How bit-identity is kept

- OCCT's operation order everywhere, including the redundant work (the least-squares fall-through from the plain
  block into the tangency block, Error recomputing the curve point by point).
- `std::max`/`std::min` keep their NaN behaviour through `cmax(a, b) = if a < b { b } else { a }` / `cmin`
  (gradient.rs, used where OCCT calls them on values that can be NaN in failed fits).
- The linear solves call the same occt-math routines OCCT calls (math_Householder, math_Recipes `DACTCL_Decompose`
  / `DACTCL_Solve` with MinPivot 1e-20, math_Gauss) and occt-bspl's BSplCLib (`d0/d1/d2`, `locate_parameter`,
  `interpolate`, `increase_degree`, `insert_knots`, `poles_coefficients` + `cache_d1` for the Rogers–Fog parameter
  step).
- Oracle flags: `-ffp-contract=off`, goldens printed with `%.17g`.

## Exceptions and the release build

OCCT 8.0.2 is built with `-DNo_Exception`: `Standard_*_Raise_if` checks are compiled out, real `throw`s stay.

- Real throws kept as `Err`: Interpolate's Standard_ConstructionError (too few points, points too close,
  periodic with confused ends), Standard_OutOfRange in PointsToBSpline (parameter/point count mismatch),
  StdFail_NotDone from LeastSquare accessors and Interpolate::Curve, Standard_NoSuchObject from
  `LeastSquare::first_lambda`/`last_lambda` on unconstrained ends, MultiPointConstraint's OutOfRange.
- IsDone false stays `done == false` / `Option::None`: the Params forms of PointsToBSpline with a meaningless span
  (`hasMeaningfulSpan`), least squares whose system is singular.
- Compiled-out checks the port keeps as `Err` where OCCT would read out of bounds: listed in the UB section.

## Faithful quirks (kept on purpose)

- `AppParCurves_Function::Error` is always 0 without interior constraints (it reports the constraint residual,
  not the fit error); the gradient reports the fit error through MaxError3d/2d.
- `FindRealConstraints` (Approx_BSplComputeLine) asks for the tangency a second time where it means the
  curvature: a CurvaturePoint end stays CurvaturePoint whenever the line has a tangent there, whether or not it
  has a curvature (LineTool::Curvature is never called).
- The plain least-squares Perform falls through into the tangency block when an end is TangencyPoint.
- BSpGradient's `NewParameters` are the parameters of the last evaluated point, not of the minimum.
- The parameter functions keep the last successful fit when a least-squares solve fails (stale values).
- Approx_ComputeLine's CheckMultiCurve (2D curves) divides the first pole-polygon edge by sqrt(aSqNormToler) =
  Epsilon(1.0) instead of by its length, so the first turn test sees a huge vector.
- Approx_ComputeLine's default end constraints are TangencyPoint (SetConstraints changes them); the constructor
  with given parameters forces IsoParametric; the end constraints are applied again at every cut point.
- Approx_ComputeLine's ChordLength/Centripetal parameters divide every parameter, the first included, by the last.
- Approx_MCurvesToBSpCurve shares one pole counter between the 3D and 2D loops (`kpol`), as OCCT does.
- GeomAPI_PointsToBSplineSurface sets the continuity on the first (V) computer only; the U pass keeps
  BSplComputeLine's default. Interpolate is Init with degrees 3..3, C2 and Tol3D = -1 (which calls Interpol).
- GeomAPI_PointsToBSpline (Params form) maps the knots back onto the given parameter range; Geom2dAPI's does not
  (knots stay on [0, 1]).
- Geom2dAPI_PointsToBSpline's YValues form inserts the knots with BSplCLib::InsertKnots, epsilon(1.0), Add true.

## OCCT undefined behaviour excluded from the goldens

The oracles mark these cases `"ub": n` and print no result; the Rust tests skip them. Each was found by a crash or
by ASan (oracle/approx_asan.sh compiles the AppParCurves/AppDef/Approx instantiations, math, BSplCLib and PLib into
the oracle with -fsanitize=address) and confirmed by running the marked cases (`APX_RUNUB=1` for approx_lsq).

| golden | ub | OCCT defect | the port |
|---|---|---|---|
| approx_interp | 1 | Interpolate's BuildBSpMatrix band condition: tangents at too many neighbouring points make the band matrix write outside its storage | computes on (no check); not compared |
| approx_interp | 2 | `with_parameters` with a parameter count different from the point count (the check is a compiled-out Raise_if) | `Err(Construction)` |
| approx_lsq | 3 | LeastSquare: a CurvaturePoint end on the plain Perform path reads uninitialised B2/poles; (Tangency, Curvature) lambdas; the V1t forms when an end was not constrained at construction | computes on; not compared |
| approx_lsq, approx_fit | 5 | math_Householder with more poles than points: the DimensionError check is compiled out and Perform reads Q(l+1, l+1) past the matrix before returning not done | occt-math returns `Err(Dimension)` first; same not-done outcome |
| approx_fit | 1 | BSplineCompute: a CurvaturePoint end where the line has tangent and curvature vectors reaches the plain least-squares path, which reads never-written matrix entries; or given multiplicities above dmin + 1 | not compared |
| approx_fit | 4 | Geom2dAPI YValues with knots outside [0, 1] or ends not at 0 and 1: InsertKnots writes past its arrays (heap corruption) | not compared |
| approx_fit | 5 | Geom2dAPI YValues with DX = 0: coincident knots, LocateParameter walks past the last knot, SplineFunction writes outside its matrix | not compared |
| approx_fit | 6 | Gradient BFGS whose first least-squares fit fails: the function's FVal and gradient are uninitialised when BFGS starts | not compared |
| approx_cl | 3 | ComputeLine with least squares and a CurvaturePoint end on a line with curvatures: the plain Perform's never-written entries (as approx_lsq ub 3), at the ends and at every cut point | not compared |
| approx_fit | 7 | SetKnotsAndMultiplicities with cutting, when the given knots fail: the cutting loop calls Compute with a fresh multiplicity array it never fills (myhasmults stays true), nbpoles comes from uninitialised heap | not compared |

Approx_ComputeLine never initialises `tolreached`; it is set when a piece reaches the tolerance or a part fails.
The oracle builds the computer in zeroed memory, and the port reports the unset state as `None`, compared only
when set (1,647 of 1,814 runs).

Also uninitialised but harmless to the goldens: LeastSquare's lambda1/lambda2 members before a tangency Perform
writes them (the oracle prints the lambdas only when written: key `lm`). Given multiplicities with a degree range
make SplineFunction write column 0 when a tried degree has fewer poles than degree + 1; the oracle uses a single
degree with given multiplicities.

Three MALLOC_PERTURB_ runs (unset, 165, 90) of each oracle give identical output, and the ASan builds print the
goldens byte for byte, so no uninitialised read reaches a compared value.

## Private helpers that belong in another crate

- `plib_ext::eval_lagrange` (PLib::EvalLagrange) → occt-bspl's PLib.

## Tests and agreement

`tests/interp.rs` (goldens/approx_interp.json, oracle/approx_interp.cpp, seed 0xA9910C01, 6.8 MB),
`tests/lsq.rs` (approx_lsq, seed 0xA9910C02, 16.3 MB), `tests/fit.rs` (approx_fit, seed 0xA9910C03, 10.1 MB),
`tests/cl.rs` (approx_cl, seed 0xA9910C04, 10.6 MB), `tests/surf.rs` (approx_surf, seed 0xA9910C05, 7.3 MB).
Shared input generators: oracle/approx_common.hxx (points: random, collinear, near-coincident, clustered, on
smooth curves with noise; multi-lines with 1–3 3D and 0–2 2D curves, tangents and curvatures at ends and interior
points, zero and reversed tangents). Each case is compared value by value with `occt_testkit::Agreement` at 0 ulps.

| golden | what | cases (UB skipped) | OCCT failures agreed | values | 0-ulp |
|---|---|---:|---:|---:|---:|
| approx_interp | GeomAPI/Geom2dAPI_Interpolate: periodic, given/chord parameters, tangents at all/some/end points, scaled or not, near-degenerate point sets | 2,800 (13) | 389 | 154,409 | all |
| approx_lsq | LeastSquare, Bezier and B-spline, every Perform form, every end-constraint pair, given knots and multiplicities | 3,000 (609) | 398 not done | 226,059 | all |
| approx_fit | BSplineCompute (random degree ranges, tolerances, cutting, squares/gradient, all parametrisations, given knots, knots + mults, parameters, periodic, continuity) | 600 (43) | 34 | | |
| ″ | Gradient / BSpGradient (with and without lambdas) | 600 (2) | 22 | | |
| ″ | BFGS on ParFunction / BSpParFunction: iterations, location, minimum, objective call counts | 600 (92) | — | | |
| ″ | GeomAPI/Geom2dAPI_PointsToBSpline: ParType, Params and YValues forms, tolerance-driven degree and knot growth | 600 (41) | 8 | | |
| ″ | approx_fit total | 2,400 (178) | 64 | 157,769 | all |
| approx_cl | ComputeLine: 0–3 3D and 0–2 2D curves, 2–81 points, degree ranges 1–15, tolerances 1e-7–1, 0–5 iterations, cutting or not, least squares or gradient, 3 parametrisations, default or set end constraints, given parameters; SplineValue of every result (2,378 Bezier pieces, 422 multi-piece splines, 186 interpolated and 48 two-point pieces) | 2,000 (34) | 152 | 230,722 | all |
| approx_surf | PointsToBSplineSurface: 2–11 × 2–11 grids (wavy and ruled sheets with noise, random, repeated columns, nearly flat, closed rings), degrees 1–11, 7 continuities, 3 parametrisations, tolerances 1e-7–1, periodic; Z grids with origins and steps; interpolation | 1,200 | 6 | 207,813 | all |
| **total** | | **11,400 (834)** | **1,009** | **976,772** | **976,772 (100%)** |

Integers (degrees, multiplicities, all-approximated / tolerance-reached / done flags, iteration and call counts,
piece pole and parameter counts): 19,482 compared in approx_fit, 16,622 in approx_cl and 18,030 in approx_surf,
all equal; BSplineCompute's growth ranges up to degree 10 and 78 knots in the
goldens. BFGS: 273 runs done, iterations equal in all; call counts (Value, Gradient, Values) equal in all 508.

Run: `cargo test -p occt-approx --release` (about 2.5 s). Regenerate: `make -C oracle bin/approx_interp
bin/approx_lsq bin/approx_fit bin/approx_cl bin/approx_surf`, then `oracle/bin/<name> > goldens/<name>.json`. ASan: `oracle/approx_asan.sh`.
`APX_ONLY=<case>` runs one oracle case; `APX_TRACE=1` (approx_fit) prints each case's input to stderr;
`APX_DBG=1 cargo test …` prints each mismatching case.

## Benchmarks

`cargo run --release -p occt-approx --example bench` vs `oracle/bin/approx_bench` (same inputs, splitmix64 seed
0xa9910b, noisy samples of smooth space curves, best of 5, ns/op; checksums identical on every line):

| op | OCCT | Rust | Rust/OCCT |
|---|---:|---:|---:|
| GeomAPI_Interpolate, 40 points | 3,420 | 4,700 | 1.38 |
| LeastSquare Bezier, 30 points, 7 poles | 8,850 | 11,600 | 1.31 |
| GeomAPI_PointsToBSpline 3D, 40 points, tol 1e-3 (least squares) | 123,900 | 166,500 | 1.35 |
| Geom2dAPI_PointsToBSpline, 30 points, tol 1e-2 (BFGS gradient) | 314,000 | 545,000 | 1.72 |
| AppDef_Compute, 40 points, degrees 4–8, cutting, gradient | 1,354,000 | 2,562,000 | 1.89 |

Rust is slower on every line, most on the gradient (BFGS) paths. The time is spread over the least-squares solves (occt-math Matrix indexing with
bounds checks, a heap Matrix per Perform as in OCCT); perf is not available on this machine
(perf_event_paranoid), so no profile yet. Follow-up below.

## Not ported

- AppParCurves_ResolConstraint (Uzawa solve for interior PassPoint/Tangency/Curvature constraints): the Gradient
  functions return `Error::NotImplemented` when a line has interior constraints (`has_interior_constraints`).
- AppDef_Variational and the W1/W2/W3 (smoothing weights) forms of PointsToBSpline; AppDef_TheVariational's
  criterion classes.
- GeomAPI_PointsToBSplineSurface's Variational form (Init with Weight1/2/3, AppDef_Variational).
- AdvApprox (Approx_Curve3d/2d, ApproxAFunction), Approx_SameParameter, Approx_CurveOnSurface, GeomLib.
- Periodic BSplineCompute (`set_periodic(true)`) is ported and in the goldens only as OCCT runs it (the flag
  changes the multiplicities); periodic Bezier fitting does not exist in OCCT.

## Gaps and follow-ups

- Speed: profile the least-squares path (likely Matrix `(i, j)` indexing and `Vector` bounds checks in
  occt-math; an unchecked row-slice API there would help every port that does linear algebra).
- occt-bspl: take `PLib::EvalLagrange` (here in `plib_ext.rs`).
- Line tools other than AppDef_MyLineTool (points added between points, MakeMLOneMorePoint): ComputeLine has the
  branches, untested here because AppDef never takes them.
- Next ports in this area, in order: ResolConstraint (unlocks interior constraints), AdvApprox (needed by GeomConvert_ApproxCurve in occt-convert and by Approx_SameParameter),
  Variational (then the smoothing forms of PointsToBSpline and PointsToBSplineSurface).
