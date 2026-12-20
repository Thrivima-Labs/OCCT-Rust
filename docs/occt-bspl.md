# occt-bspl: OCCT 8.0.2 PLib, BSplCLib and BSplSLib in Rust

Status: the requested scope is ported, plus Resolution, EvalBsplineBasis, the flat-knot Eval and Interpolate
(BuildBSpMatrix, FactorBandedMatrix, SolveBandedSystem, BuildSchoenbergPoints).

Agreement with OCCT 8.0.2:
- All **1,832,436** golden floating-point values, from **3,047** cases in 8 goldens, are **bit-identical**.
- Every one of the 37 agreement groups asserts a budget of **0 ulps**, and every group's worst is 0.
- **50,189** integer results are compared exactly and also agree. These are spans, first indices, knot
  indices and multiplicities, error codes, and pole and knot counts.

```sh
make -C oracle && for b in bspl bspl_cache bspl_plib bspl_knots bspl_modify bspl_surf bspl_res bspl_interp; do oracle/bin/$b > goldens/$b.json; done
cargo test --release -p occt-bspl                      # 10 tests in 8 files, compared with the goldens
oracle/bin/bspl_bench                                  # OCCT timings
cargo run --release -p occt-bspl --example bench       # Rust timings: same inputs, same checksums
```

Dependencies and lints:
- The crate depends only on occt-gp, for the Pnt, Vec3 and XYZ point types. occt-testkit and serde_json
  (float_roundtrip) are test-only.
- There is no `unsafe`.
- `cargo clippy --all-targets` reports 0 warnings. Five style lints are allowed crate-wide, because they would
  ask to restructure OCCT's index arithmetic and argument lists. Keeping those lets each line be checked
  against the C++.

## Ported files

| OCCT 8.0.2 (src/FoundationClasses/TKMath) | Rust |
|---|---|
| PLib/PLib.cxx: Bin, RationalDerivative, RationalDerivatives, EvalPolynomial, NoDerivativeEvalPolynomial, EvalPoly2Var, SetPoles, GetPoles, CoefficientsPoles, Trimming | `plib` |
| BSplCLib/BSplCLib.cxx: Hunt, First/LastUKnotIndex, FlatIndex, LocateParameter (4 overloads), MaxKnotMult, MinKnotMult, NbPoles, KnotSequence(Length), KnotsLength, Knots, KnotForm, MultForm, KnotAnalysis, Reparametrize, Reverse (knots, mults, arrays), IsRational, FlatBezierKnots, BuildKnots, PoleIndex, BuildBoor, BoorIndex, GetPole, BoorScheme, AntiBoorScheme, Derivative, Bohm, BuildEval, Eval (the inner basis Eval), PrepareInsertKnots, InsertKnots, InsertKnot, RaiseMultiplicity, RemoveKnot, IncreaseDegreeCountKnots, IncreaseDegree, PrepareUnperiodize, Unperiodize, PrepareTrimming, Trimming, Resolution (raw), SolveBandedSystem, BuildSchoenbergPoints, Interpolate, Eval (flat knots, plain and rational, with ExtrapMode) | `bsplclib` |
| BSplCLib/BSplCLib_CurveComputation.pxx (the templates behind the gp_Pnt / gp_Pnt2d / 1-D overloads in BSplCLib_1/_3.cxx and BSplCLib_BzSyntaxes.cxx): D0..D3, DN, the Bezier forms, BuildCache, CacheD0..D3, PolesCoefficients, the point forms of InsertKnots/InsertKnot/RaiseMultiplicity/RemoveKnot/IncreaseDegree/Unperiodize/Trimming, Resolution, Eval (point, homogeneous or not), Interpolate | `bsplclib`, generic over `Coords<D>` (f64, `[f64; D]`, Pnt, Vec3, XYZ) |
| BSplCLib/BSplCLib_2.cxx: BuildBSpMatrix, FactorBandedMatrix, EvalBsplineBasis | `bsplclib` |
| BSplCLib/BSplCLib_CacheParams.hxx | `cache::CacheParams` |
| BSplCLib/BSplCLib_Cache.cxx/.hxx | `cache::CurveCache<D>` |
| BSplSLib/BSplSLib.cxx: RationalDerivative, HomogeneousD0/D1, D0..D3, DN, IsRational, BuildCache, CacheD0..D2, SetPoles, GetPoles, InsertKnots, RemoveKnot, IncreaseDegree, Unperiodize (U or V), Resolution | `bsplslib` (the surface is a `Surface<'a, P>` view: row-major `nb_u x nb_v` poles and weights) |
| BSplSLib/BSplSLib_Cache.cxx/.hxx | `scache::SurfaceCache` |

Each module starts with a comment naming its OCCT sources. Names are OCCT's in snake_case. Overloads get a
suffix, for example:
- `locate_parameter_knots` / `_flat` / `_core`
- `insert_knots` (flat poles) / `insert_knots_poles` (points)
- `eval_extrap` / `eval_extrap_rational` / `eval_point`
- `resolution` / `resolution_poles`

Indexing:
- Arrays are plain slices.
- Every index that crosses the API keeps OCCT's 1-based value: knot, pole, span and first-non-zero indices,
  and pivot rows.
- Bezier evaluation is the B-spline special case with `flat_bezier_knots`, as in OCCT.

## How bit-identity is kept

- **Operation order.** Every loop keeps OCCT's operation order, including operand order (`a * b` versus
  `b * a`, `x * inverse` versus `x / y`) and where it accumulates. The oracle is built with
  `-ffp-contract=off`, and libTKMath has no FMA, so matching order gives 0 ulps.
- **Unrolled branches.** OCCT's unrolled dimension-specific branches (`Dimension == 3` in RationalDerivative,
  the 2/3/4 cases of Resolution, EvalPolynomial's dimension switch) do the same operations as its general
  loop. They are ported once, generically. Constant-dimension copies are made with a dispatch macro, so the
  compiler unrolls them.
- **Floating-point helpers.** `Epsilon(x)`, `nextafter` and `ElCLib::InPeriod` are reproduced exactly (see
  "Private helpers").

## Allocation and speed

- **Curve and surface evaluation (D0..DN, Bohm, BuildCache, the caches) allocates nothing.**
  - OCCT's `NCollection_LocalArray` becomes a stack buffer in tiers sized by degree. Small requests clear only
    32 doubles: OCCT's buffer is uninitialised, but ours must be written once.
  - Surface evaluation keeps its large tier in a separate `#[inline(never)]` frame, so low degrees do not pay
    for stack probing.
- **Inner loops.** `eval` and `bohm` switch to slice-based inner loops (`split_at_mut` + `zip`) only for long
  rows (dimension above 4, that is surfaces). For curves the index form was faster.
- **Modification routines.**
  - They allocate their output arrays, as OCCT does.
  - The point forms keep their flat copies on the stack up to 256 doubles.
  - Interpolate keeps its matrix on the stack up to 2048 doubles, as OCCT does.

## Benchmarks

Setup:
- `examples/bench.rs` is paired with `oracle/bspl_bench.cpp`. Both use the same splitmix64 inputs (seed
  0xb5b1) and the same loops.
- Inputs are a cubic curve with 20 knots (gaps uniform in [0.5, 1.5]) and a bicubic surface with 9×7 knots.
  The parameters are 1024 random values, a sorted sweep, and a 32×32 grid.
- Each figure is ns/op, the minimum over 3 alternating runs of each binary, each run being the best of 5.
- The checksums of every operation are equal between the two programs.
- The machine was shared (16 cores, load about 5 from other jobs), so differences under about 5% are noise.

| operation | Rust ns | OCCT ns | OCCT / Rust |
|---|---:|---:|---:|
| curve_d0 | 26.1 | 46.2 | 1.77x |
| curve_d1 | 33.9 | 51.4 | 1.52x |
| curve_d2 | 39.1 | 52.3 | 1.34x |
| curve_d0_rational | 30.7 | 52.1 | 1.70x |
| curve_d1_rational | 53.5 | 67.8 | 1.27x |
| curve_d2_rational | 62.0 | 72.2 | 1.16x |
| cached_curve_d0_sweep | 7.4 | 16.8 | 2.28x |
| cached_curve_d1_sweep | 15.6 | 16.8 | 1.08x |
| cached_curve_d2_sweep | 15.8 | 20.8 | 1.32x |
| cached_curve_d0_random | 54.3 | 59.7 | 1.10x |
| cached_curve_d1_rat_sweep | 28.3 | 28.7 | 1.01x |
| surface_d0 | 106.5 | 124.4 | 1.17x |
| surface_d1 | 168.0 | 162.6 | 0.97x |
| surface_d0_rational | 119.7 | 145.8 | 1.22x |
| surface_d1_rational | 242.5 | 234.5 | 0.97x |
| cached_surface_d0_grid | 68.3 | 63.6 | 0.93x |
| cached_surface_d1_grid | 83.8 | 86.0 | 1.03x |
| cached_surface_d0_random | 273.4 | 242.7 | 0.89x |
| cached_surface_d1_rat_grid | 165.7 | 158.4 | 0.96x |
| insert_knot | 259.6 | 252.7 | 0.97x |
| insert_knot_rational | 350.1 | 326.5 | 0.93x |

Summary:
- Rust is faster on all 11 curve operations, by 1.01x to 2.28x.
- Surfaces are within ±11%. The slowest is cached_surface_d0_random at 0.89x: a cache rebuild for nearly
  every random point, dominated by `build_cache`'s Bohm over a 4×4 grid of 3-D poles.
- Profiling showed span location ×2 at about 13 ns of the 62 ns spent in surface `prepare_eval`. The rest is
  the pole copy, which keeps OCCT's order.
- `perf` was not available (perf_event_paranoid=4), so the remaining surface gap was not traced further.

## Tests and agreement

| test (tests/) | golden (oracle/) | cases | values compared, all 0 ulps |
|---|---|---:|---|
| curve.rs | bspl.json (bspl.cpp) | 300 | Bezier D0..D3 19,800 · PolesCoefficients 1,590 · D0..D3 3-D 144,600 · 2-D 96,400 · 1-D 48,200 · flat-knot D0/D2 57,840 · DN 20,052 |
| cache.rs | bspl_cache.json | 180 | BSplCLib_Cache 3-D 120,810 · 2-D 80,540 · old BuildCache/CacheD0..D3 25,326 |
| plib.rs | bspl_plib.json | 1,001 | Bin 351 · EvalPolynomial 11,678 · EvalPoly2Var 246 · RationalDerivative(s) 8,542 · CoefficientsPoles/Trimming 9,846 |
| knots.rs | bspl_knots.json | 300 | knot utilities 69,607 (+37,887 integers) |
| modify.rs | bspl_modify.json | 400 | 111,230 (insert 360, insert-one 360, raise 282, remove 227, degree 308, unperiodize 117, trim 359, Bezier degree 40 cases) |
| surface.rs | bspl_surf.json | 150 | D0..D3 108,000 · flat knots 37,800 · homogeneous 28,800 · DN 5,400 · old cache 24,705 · BSplSLib_Cache 54,000 · modification 169,904 (insert 150, degree 128, remove 140, unperiodize 50) |
| res.rs | bspl_res.json | 416 | curve Resolution 1,512 · EvalBsplineBasis 144,418 · Eval 97,251 · rational Eval 133,540 · point Eval 29,260 · surface Resolution 400 (+12,302 integers) |
| interp.rs | bspl_interp.json | 300 | Schoenberg 3,222 · BuildBSpMatrix 40,322 · FactorBandedMatrix 40,322 · SolveBandedSystem 32,220 · rational 25,776 · Interpolate 28,926 |

The cases cover a range of curves and parameters:
- Curves of degree 1 to 9, with some of degree 10 to 20. They include periodic, rational, clamped and
  unclamped curves, multiple knots, tiny knot gaps, uniform knots on [0, 1], and integer knots.
- Parameters include random values, every knot, the doubles either side of each knot, the ends, and values
  outside the domain.
- Surfaces mix degrees 1 to 12 in each direction, with periodic and rational variants in U, V or both.

## Deviations, and OCCT undefined behaviour kept out of the goldens

AddressSanitizer runs of the oracles found inputs on which OCCT reads or writes out of bounds. These are kept
out of the goldens, and the Rust behaviour on them is a choice, not a port:

1. **Non-periodic flat knots whose domain end lies inside a run of equal flat knots.**
   - OCCT: the zero-span loop of LocateParameter walks past the last span.
   - Rust: `locate_parameter` clamps the span to `last - 1`. This is the only behavioural deviation on these
     inputs.
   - Goldens: `bspl_gen.hxx` rejects such curves.
2. **Degree-0 KnotSequence on periodic knots.**
   - OCCT: writes before the array.
   - Goldens: test it non-periodic only.
3. **IncreaseDegree on non-periodic curves whose end multiplicities are below degree + 1.**
   - OCCT: reads out of bounds and produces garbage multiplicities.
   - Goldens: test clamped or periodic curves only.
4. **InsertKnots with repeated add-knots and Add = false.**
   - OCCT: PrepareInsertKnots counts fewer poles than InsertKnots writes.
   - Goldens: keep added knots distinct.
5. **RaiseMultiplicity outside the domain.**
   - OCCT: writes out of bounds.
   - Goldens: use interior domain knots only.
6. **The flat-knot Eval with PeriodicFlag.**
   - OCCT: indexes poles up to NbPoles + Degree.
   - Goldens: the oracle passes the first Degree poles repeated at the end, which is what the routine expects.
7. **The flat-knot Eval's extrapolating branch (ExtrapMode < Degree past an end).**
   - OCCT: evaluates a degree-Degree polynomial from only LocalRequest + 1 computed coefficients. The rest of
     its NCollection_LocalArray is uninitialised stack, so the result is undefined.
   - Rust: uses 0 for the missing coefficients.
   - Goldens: this branch is not compared; the non-extrapolating path is.
8. **The rational flat-knot Eval's weight result.**
   - OCCT: clears `WeightsResults[Index]`, where Index steps by ArrayDimension, but accumulates into
     `WeightsResults[Index2]`, which steps by 1. So the weight derivatives add onto whatever the caller had.
   - Rust: copies this, bounds-checked.
   - Goldens: both sides start from a zeroed array of (request + 1) × dimension values.
9. **BuildBSpMatrix rows whose first non-zero basis function falls outside the band** (parameters out of
   order).
   - OCCT: writes outside the row.
   - Rust: returns error 3.
   - Goldens: the oracle skips such cases.
   - Also, a contact order ≥ degree + 1 makes OCCT read a basis row it never wrote; Rust returns error 2.
10. **Exceptions become `Err(Error)`.**
    - Each OCCT exception (Standard_OutOfRange, ConstructionError, DimensionError, Failure) becomes an
      `Err(Error)` raised under the same conditions.
    - Interpolate's pivot index (InversionProblem) is set by OCCT just before it throws. It is lost with the
      `Err`. Call `factor_banded_matrix`, which returns the pivot row, to get it.

## Private helpers (would belong to occt-gp / Standard)

occt-gp was not edited. These stand in for what it does not export:
- `epsilon(x)`: Standard_Real `Epsilon`, that is `nextafter(x, ±DBL_MAX) - x`. It is public because callers
  pass it as a tolerance.
- `nextafter_up` / `nextafter_down`.
- `precision_is_infinite`: Precision::IsInfinite.
- `in_period`: ElCLib::InPeriod.
- The `Coords<D>` trait, implemented for f64, `[f64; D]`, Pnt, Vec3 and XYZ, so one generic routine serves
  OCCT's gp_Pnt, gp_Pnt2d and 1-D overloads.
- `gp::Resolution()` and `RealSmall()` are the constant `f64::MIN_POSITIVE` where used.

## Not ported

- **PLib:**
  - JacobiParameters, NivConstr, ConstraintOrder, HermiteInterpolate, HermiteCoefficients, EvalLagrange,
    EvalCubicHermite, EvalLength, UTrimming, VTrimming.
  - The classes PLib_JacobiPolynomial, PLib_HermitJacobi and PLib_DoubleJacobiPolynomial.
- **BSplCLib:**
  - MovePoint, MovePointAndTangent, FunctionMultiply, FunctionReparameterise, MergeBSplineKnots,
    TangExtendToConstraint, Intervals, UnitWeightsData.
  - BSplCLib_EvaluatorFunction, used by FunctionMultiply and FunctionReparameterise.
  - The extrapolating branch of Eval is ported but cannot be checked (item 7 above).
- **BSplSLib:**
  - Interpolate, Iso, Reverse (poles), PolesCoefficients, CoefsD0..D2, MovePoint, FunctionMultiply,
    BSplSLib_EvaluatorFunction.
  - Surface `IncreaseDegree`, `InsertKnots`, `RemoveKnot` and `Unperiodize` act in one direction, as OCCT's
    do. There is no two-direction convenience wrapper.

## Gaps

- **Surface evaluation and the surface cache are 3–11% slower than OCCT in 5 of the 8 surface benchmarks**
  (D1, rational D1, d0 grid, d0 random, rational D1 grid). D0 and d1 grid are faster. Candidates:
  - the pole copy in `prepare_eval`;
  - `build_cache` for surfaces;
  - an untraced cost in the rational D1 path.
  - `perf` was unavailable to profile further.
- **Rational evaluation goes through `plib::rational_derivative_core`.** It is now dispatched to constant
  dimensions 1, 2 and 3. Other dimensions use the general loop.
- **InsertKnot is at 0.97x of OCCT, and 0.93x rational.** What remains is the generic InsertKnots walk.
- **Allocation in modification routines.** InsertKnots and the other modification routines allocate their
  outputs and, for large inputs, their flat copies. This matches OCCT, but it is not allocation-free.
