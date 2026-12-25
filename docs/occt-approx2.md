# occt-approx2: AdvApprox, Approx_SameParameter, Approx_CurveOnSurface, Approx_Curve3d/2d, GeomLib (part), PLib Jacobi/Hermit, math_Uzawa, AppParCurves_ResolConstraint

`crates/occt-approx2` ports the OCCT 8.0.2 approximation layers that sit on top of occt-approx: AdvApprox
(B-spline approximation of a function through Jacobi polynomials, with dichotomic, preferred and
preferred-and-recursive cutting), PLib_JacobiPolynomial and PLib_HermitJacobi, Approx_SameParameter (the
reparametrisation BRepLib::SameParameter runs), Approx_CurveOnSurface (3D and 2D curves of a curve on a surface,
with the isoline fast path), Approx_Curve3d / Approx_Curve2d, part of GeomLib (To3d, SameRange, BuildCurve3d,
the parameter-array helpers and deviation measures, GeomLib_MakeCurvefromApprox), math_Uzawa and
AppParCurves_ResolConstraint (constrained Bezier poles). Every result is checked against OCCT 8.0.2 itself:
**2,307,970 values over 15,934 cases and records, all bit-identical (0 ulps)**. Integers are all equal too:
evaluator call counts in 839/839 AdvApprox runs, Uzawa iteration counts in 408/408 runs, SameParameter's exit
paths and loop counts, the CurveOnSurface cut tool and isoline choice, and knot counts. 477 OCCT throws are matched
by `Err`, 155 Uzawa not-done runs and every IsDone flag agree, and the 204 inputs on which OCCT's behaviour is
undefined are refused with `Err`. All seven oracles run clean under AddressSanitizer + UBSan and print the goldens
byte for byte.

## Design notes

- AdvApprox's evaluator is a trait (`adv_approx::EvaluatorFunction`) called with OCCT's arguments (dimension,
  start/end, parameter, derivative order, result, error code); call counts match OCCT's, so a port of a caller's
  evaluator can be checked by count. Cutting strategies are the `Cutting` trait (Dicho, Pref, PrefAndRec).
- Approx_SameParameter and Approx_CurveOnSurface take occt-brepadaptor's `CurveAdaptor`, `Curve2dAdaptor` and
  `SurfaceAdaptor` (the Adaptor3d/Adaptor2d handles OCCT takes); `SameParameter::new(&HCurve, &HCurve2d,
  &HSurface, tol)` is the Geom form. Both keep a `trace` (SameParameter: initial and final sample counts, loop
  passes, approximation runs, evaluator calls, exit path; CurveOnSurface: isoline, cut tool, evaluator calls)
  that is not OCCT interface; the tests compare it with counters the oracle reads the same way.
- The isoline code of Approx_CurveOnSurface (isIsoLine, buildC3dOnIsoLine) is two free functions
  (`is_iso_line`, `build_c3d_on_iso_line`) because GeomLib::BuildCurve3d calls the same code.
- math_Uzawa works on dense 0-based copies of the constraint matrix (row-major and transposed) so each sum stays in
  a register; the operations and their order are OCCT's. ResolConstraint is generic over occt-approx's
  `MultiLineTool`, like the .gxx over its line tool.

## OCCT files → Rust modules

| OCCT 8.0.2 | Rust |
|---|---|
| AdvApprox_ApproxAFunction (+ .lxx), AdvApprox_SimpleApprox, AdvApprox_Cutting, AdvApprox_DichoCutting, AdvApprox_PrefCutting, AdvApprox_PrefAndRec, AdvApprox_EvaluatorFunction | `adv_approx.rs` |
| PLib_JacobiPolynomial (.cxx, _Data.pxx, _Coeffs.pxx), PLib::JacobiParameters, NivConstr, HermiteInterpolate | `plib_jacobi.rs`, `plib_jacobi_data.rs` (tables converted mechanically, same literals) |
| PLib_HermitJacobi, PLib::HermiteCoefficients | `plib_hermit_jacobi.rs` |
| Approx_SameParameter (with Approx_SameParameter_Evaluator, the cubic change-of-variable interpolation and the sample growth loop) | `approx_same_parameter.rs` |
| Extrema_LocateExtPC / Extrema_GenLocateExtPC / Extrema_GLocateExtPC and Extrema_ExtPC on an Adaptor3d_Curve, as SameParameter uses them | `extrema_pc.rs` (private, see follow-ups) |
| Approx_CurveOnSurface (Perform, isIsoLine, buildC3dOnIsoLine, the evaluator), Adaptor3d_HSurfaceTool::IsSurfG1 | `approx_curve_on_surface.rs` |
| Approx_Curve3d, Approx_Curve2d | `approx_curve.rs` |
| GeomLib_MakeCurvefromApprox | `geomlib/make_curve_from_approx.rs` |
| GeomLib::To3d, SameRange, BuildCurve3d, RemovePointsFromArray, DensifyArray1OfReal, FuseIntervals, EvalMaxParametricDistance, EvalMaxDistanceAlongParameter | `geomlib/tools.rs` |
| math_Uzawa | `math_uzawa.rs` |
| AppParCurves_ResolConstraint.gxx (AppDef_ResConstraintOfMyGradientOfCompute): constructor, NbConstraints, NbColumns, ConstraintMatrix, InverseMatrix, Duale, ConstraintDerivative | `resol_constraint.rs` |

## How bit-identity is kept

- Operation order, branch structure, iteration tests and loop bounds are OCCT's; sums are accumulated in OCCT's
  order (`a += b` stays `a += b`, never a fused or reassociated form). Oracles are built with
  `-ffp-contract=off`, as are OCCT's libraries here.
- `std::max` / `std::min` keep their NaN behaviour through `cmax` / `cmin` (first argument returned unless the
  second compares greater/less).
- Jacobi and Hermite tables are the same decimal literals as OCCT's .pxx files, so the same doubles.
- libm: `sqrt`, `pow`, `sin`, `cos` only through the same calls OCCT makes (Rust's `f64` methods call the same
  glibc functions on this platform).

## Exceptions and the release build

OCCT's `Raise_if` checks are compiled out of the release build; the real `throw`s remain. The port returns `Err`
where OCCT throws (Standard_ConstructionError in AdvApprox for bad continuity / degree / segment counts and for
G1/G2 orders; Standard_OutOfRange in PLib_JacobiPolynomial for degrees beyond the tables; StdFail_NotDone from
accessors). Where a `Raise_if` guards an access whose violation would read or write out of range, the port also
returns `Err` (marked in the code), as no defined OCCT result exists to match.

## Faithful quirks

- Approx_CurveOnSurface stores the approximated curve and its error even when the approximation is rejected
  (IsDone false); the accessors return them, as OCCT's do.
- Approx_Curve2d calls `C2D->Trim(First, Last)` and discards the result (the call can still throw), so the C2/C3
  breaks it cuts at are those of the whole adaptor; C2/C3 continuities cut with PrefAndRec, weight 5.
- ResolConstraint: in the tangent cross-relation rows a 3D curve whose tangent is largest along Y reuses the
  previous T1; the 2D right-hand side reads the multipoint's (i − nb3d)-th 2D point, i being the constraint number;
  ConstraintDerivative reads 2D tangents at curve index k and rewrites the cross-relation rows of the constraint
  matrix itself; the Tabs buffers persist between calls as OCCT's member arrays do.
- math_Uzawa sizes Errinit by the columns and fills only the rows: InitialError's tail is OCCT's uninitialised
  memory, so the goldens and tests compare its first rows only.
- GeomLib::To3d takes OCCT's axes inputs as given (no recomputation of the gp_Ax2 from its X direction, which would
  move ulps).

## OCCT undefined behaviour excluded from the goldens

Each oracle detects these inputs itself, flags the case `"ub"`, and the tests require the port to return `Err`:

| where | OCCT behaviour | cases |
|---|---|---:|
| Approx_SameParameter::IncreaseInitialNbSamples, pcurve and 3D ranges differ so the sample count grows past NB_SAMPLES | reads an uninitialised stack array (ASan does not see it) | 27 |
| GeomLib::DensifyArray1OfReal leaving entries unset | returns uninitialised array entries | 13 |
| math_Uzawa, equalities only, math_Crout fails | Inverse() of an undone Crout (garbage, sometimes a crash) | 37 |
| math_Uzawa / ResolConstraint with more constraint rows than unknowns | writes past Errinit (heap corruption, crashes) | 127 |

The ResolConstraint oracle also runs each case in a child process and would flag any crash (`"ub": 2`); after the
row-count filter none crash. 2D-only ResolConstraint lines are generated only where OCCT's (i − nb3d) reads stay
in range (no 3D curves, PassPoints ≤ 2D curves); the port returns `Error::OutOfRange` outside that domain.

ASan + UBSan: `oracle/approx2_asan.sh` compiles the OCCT sources under test into each oracle (AdvApprox, PLib,
math_Uzawa, math_Crout, AppParCurves, AppDef_ResConstraint, Approx_*, Adaptor3d_CurveOnSurface, GeomLib, BSplCLib,
the converters); all seven oracles run clean and their output equals the golden.

## Private helpers that belong in another crate

- `extrema_pc.rs` (Extrema_LocateExtPC on an Adaptor3d_Curve, ExtPC through an adaptor tool) → occt-extrema
  (occt-check carries another private copy).
- `Error::Approx` wraps occt-approx's error for ResolConstraint's MultiCurve writes; nothing to move.

## Tests and agreement

Tests in `crates/occt-approx2/tests/`, goldens in `goldens/`, oracles in `oracle/approx2_*.cpp` (shared generators
in `oracle/approx2_common.hxx`: random B-spline/Bezier/elementary/offset surfaces and pcurves, edges with
separate 3D and pcurve ranges, reparametrisation functions, analytic evaluator functions for AdvApprox).

| golden (size) | what | cases | OCCT failures agreed | UB refused | values | 0-ulp |
|---|---|---:|---:|---:|---:|---:|
| approx2_adv (9.5 MB) | AdvApprox_ApproxAFunction on 1–3 dimension sets, 3 cutting tools, orders C0–C2, degrees and segment limits; evaluator call counts equal 839/839; 10,712 knots | 950 | 111 throws | — | 426,271 | all |
| approx2_plib (8.1 MB) | Jacobi/Hermit: Gauss tables, MaxValue, MaxError, AverageError, ReduceDegree, ToCoefficients, D0–D3; HermiteCoefficients | 5,197 | 243 throws | — | 295,204 | all |
| approx2_sameparam (6.6 MB) | Approx_SameParameter on edges over 6 surface kinds, 2D/3D range mismatches, tolerances; exits {0: 345, 1: 44, 4: 290, 5: 52, 6: 342}, flags 1,073/1,073 | 1,100 | — | 27 | 146,110 | all |
| approx2_cos (5.6 MB) | Approx_CurveOnSurface 3D/2D/both; isoline path 193, cut tools {none 193, Dicho 804, Pref 34, PrefAndRec 169}, flags 1,200/1,200 | 1,200 | 0 | — | 104,238 | all |
| approx2_curve (6.0 MB) | Approx_Curve3d (Geom and on-surface adaptors) and Approx_Curve2d, all continuities | 1,200 | 123 throws | — | 95,087 | all |
| approx2_geomlib (9.2 MB) | BuildCurve3d 700 (plane 88, isoline 111, approximation 501), Densify 400, deviation 400, FuseIntervals 400, RemovePoints 387, SameRange 1,800, To3d 900 | 4,987 | 0 | 13 | 161,131 | all |
| approx2_resol (9.8 MB) | math_Uzawa direct and dual (Nce/Nci, 1–500 iterations; 408 done, 155 not done, iterations equal 408/408); ResolConstraint on 1–2 3D or 1–3 2D curves, 4–20 points, degree 2–9, PassPoint/Tangency, ConstraintDerivative on 554 | 1,300 | done flags 1,136/1,136 | 164 | 1,079,929 | all |
| **total** | | **15,934** | **477 throws** | **204** | **2,307,970** | **all** |

SameRange on offset 2D curves (133 records) needs Geom2dConvert_ApproxCurve, which occt-convert does not have
(`NotImplemented`); the test counts them as gaps and compares the rest.

Run: `cargo test --release -p occt-approx2` (about 3 s). Regenerate: `make -C oracle bin/<name>` then
`oracle/bin/<name> > goldens/<name>.json`. ASan: `oracle/approx2_asan.sh [outdir]` (`NAMES="…"` for a subset).

## Benchmarks

`cargo run --release -p occt-approx2 --example bench` vs `make -C oracle bin/approx2_bench && oracle/bin/approx2_bench`
(splitmix64 seed 0xa2b3, 32 inputs per op, best of 5, ns/op; checksums identical on every line):

| op | OCCT | Rust | Rust/OCCT |
|---|---:|---:|---:|
| Approx_SameParameter, bicubic patch, cubic pcurve, reparametrised interpolated 3D curve, tol 1e-5 | 827,300 | 942,100 | 1.14 |
| Approx_CurveOnSurface, 3D + 2D, C1, ≤ 16 segments, degree ≤ 14 | 326,600 | 342,400 | 1.05 |
| Approx_Curve3d, C2, tol 1e-7, ≤ 30 segments, degree ≤ 9 | 176,900 | 168,100 | 0.95 |
| PLib_JacobiPolynomial::ReduceDegree, degree 30, dimension 3 | 71 | 74 | 1.04 |
| PLib_JacobiPolynomial::ToCoefficients, degree 30, dimension 3 | 362 | 482 | 1.33 |
| math_Uzawa direct, 12 × 40 | 2,415 | 3,917 | 1.62 |
| math_Uzawa dual iteration, 6 + 6 × 40 | 93,440 | 94,750 | 1.01 |
| AppParCurves_ResolConstraint, 30 points, degree 7, 3 PassPoints + 1 tangent | 3,765 | 5,227 | 1.39 |

The heavy paths (SameParameter, CurveOnSurface, Curve3d, Uzawa dual) are within 15 % of OCCT. Uzawa's direct
branch was 3.9× before its loops moved to dense copies; what remains is math_Crout and Matrix allocation in
occt-math. ToCoefficients spends its time in Vector/slice bounds checks.

## Not ported

- Approx_CurvlinFunc and Approx_CurvilinearParameter: they need GCPnts_AbscissaPoint, which lives in
  occt-brepbuilder2, and occt-brepbuilder2 depends on this crate (cycle). Move GCPnts below both, then port.
- AppDef_Variational and the smoothing (W1/W2/W3) forms of PointsToBSpline / PointsToBSplineSurface.
- The constrained AppParCurves_Function / Gradient and their wiring into occt-approx's ComputeLine /
  BSplComputeLine (occt-approx returns `NotImplemented` on interior constraints): ResolConstraint, the piece they
  need, is here; the wiring is in occt-approx (use-only for this task).
- GeomLib: CheckBSplineCurve, CheckBSpline2dCurve, CheckCurveOnSurface, ExtendCurveToPoint, ExtendSurfByLength,
  IsClosed, IsBSplUClosed/VClosed, NormEstim, AxeOfInertia, Inertia, IsPlanarSurface, GeomLib_Tool,
  GeomLib_Interpolate, GeomLib_LogSample, GTransform, AdjustExtremity, CancelDenominatorDerivative.
- Geom2dConvert_ApproxCurve / GeomConvert_ApproxCurve (offset curves): would sit naturally on AdvApprox here, but
  occt-convert is below this crate; GeomLib::SameRange on offset curves waits for them.

## Gaps and follow-ups

- occt-extrema: take `extrema_pc.rs` (and drop occt-check's copy).
- occt-convert / crate layering: ApproxCurve (2D and 3D) for offset curves needs AdvApprox; either move AdvApprox +
  PLib Jacobi down into a crate below occt-convert or put the ApproxCurve classes here.
- occt-approx: wire `resol_constraint::ResolConstraint` into the constrained Function/Gradient (interior
  PassPoint / Tangency constraints), then AppDef_Variational.
- GCPnts below occt-brepbuilder2 and this crate, then CurvlinFunc / CurvilinearParameter.
- occt-math: a cheaper Crout / Matrix allocation path would close most of Uzawa's direct-branch gap.

## Offset-surface isos (`offset_iso.rs`)

`Geom_OffsetSurface::UIso` / `VIso` with no direct representation approximate the iso with
`AdvApprox_ApproxAFunction` (3D tolerance `Precision::Approximation`, C1, 100 segments, degree 14) through
OCCT's `Geom_OffsetSurface_UIsoEvaluator` / `VIsoEvaluator`. occt-geom sits below AdvApprox, so its `u_iso` /
`v_iso` still refuse those (`NotImplemented`); `offset_iso::u_iso` / `v_iso` answer them here (also through a
`RectangularTrimmedSurface` on such an offset), and `build_c3d_on_iso_line` uses them. Without them no edge of a
face on an offset of a surface of revolution got its 3D curve (`BRepLib::BuildCurves3d`), so simple thickening of
such a sheet failed. `tests/offset_iso.rs`: the isos follow the surface to 1e-6.

