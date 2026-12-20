# occt-geomfill

Port of OCCT 8.0.2 `ModelingAlgorithms/TKGeomAlgo/{Law, AppBlend, GeomFill}` (core sweeps/lofts geometry foundation). Across 4 deterministic goldens (949 cases, **69,627 values compared**), **69,627 are bit-identical (100.00%)**, worst difference is **0 ULPs**, and **11 error cases agree**. All 4 OCCT oracles pass AddressSanitizer (`-O1 -g -fsanitize=address -fno-omit-frame-pointer`, `ASAN_OPTIONS=detect_leaks=0`) with zero findings. `cargo clippy -p occt-geomfill --all-targets -- -D warnings` passes cleanly. Benchmarks match OCCT checksums to all 18 digits at 0.82×–2.59× OCCT speed.

## Design notes

- **`Law`** uses a closed enum `LawFunc` (`Constant`, `Linear`, `BSpFunc`, `Composite`) implementing the `LawFunction` trait (`Law_S` and `Law_Interpol` construct `LawBSpFunc`, matching OCCT).
- **`TrihedronLaw`** is a trait implemented by all 9 trihedron laws (`Fixed`, `Frenet`, `ConstantBiNormal`, `DraftTrihedron`, `DiscreteTrihedron`, `CorrectedFrenet`, `GuideTrihedronAC`, `GuideTrihedronPlan`). `Darboux` takes `(Geom2dAdaptorCurve, GeomAdaptorSurface)` directly instead of `Adaptor3d_CurveOnSurface`.
- **`LocationLaw`** (`CurveAndTrihedron`, `LocationDraft`) and **`SectionLaw`** (`UniformSection`, `EvolvedSection`, `NSections`) are traits driving `SweepFunction` and `Sweep` (both `BuildKPart` analytic surfaces and `BuildAll` via a private port of `Approx_SweepApproximation` on top of `occt_approx2::adv_approx::ApproxAFunction`).
- **`AppBlend_AppSurf` / `GeomFill_AppSurf`** share a single `AppSurf` implementation in `app_blend.rs` implementing `AppBlendApprox`.
- All dependencies are existing finished crates (`occt-gp`, `occt-math`, `occt-bspl`, `occt-geom`, `occt-convert`, `occt-approx`, `occt-approx2`, `occt-extrema`, `occt-extrema2`, `occt-bnd`, `occt-brepadaptor`, `occt-brepbuilder2`, `occt-projapprox`). No other crate was modified.

## Ported files

| OCCT 8.0.2 source | Rust module |
| --- | --- |
| `Law/Law.cxx` | `src/law/util.rs` |
| `Law/Law_Function.cxx` | `src/law/mod.rs` |
| `Law/Law_BSpline.cxx`, `Law_BSplineKnotSplitting.cxx` | `src/law/bspline.rs` |
| `Law/Law_Interpolate.cxx` | `src/law/interpolate.rs` |
| `Law/Law_Constant.cxx`, `Law_Linear.cxx`, `Law_S.cxx`, `Law_BSpFunc.cxx`, `Law_Interpol.cxx`, `Law_Composite.cxx` | `src/law/funcs.rs` |
| `AppBlend/AppBlend_Approx.hxx`, `AppBlend_AppSurf.gxx`, `GeomFill_AppSurf.cxx` | `src/app_blend.rs` |
| `GeomFill/GeomFill_Filling.cxx`, `GeomFill_Stretch.cxx`, `GeomFill_Coons.cxx`, `GeomFill_Curved.cxx` | `src/filling.rs` |
| `GeomFill/GeomFill_BezierCurves.cxx` | `src/bezier_curves.rs` |
| `GeomFill/GeomFill_BSplineCurves.cxx` | `src/bspline_curves.rs` |
| `GeomFill/GeomFill_Line.cxx`, `GeomFill_Profiler.cxx`, `GeomFill_Generator.cxx`, `GeomFill_SectionGenerator.cxx` | `src/profiler.rs` |
| `GeomFill/GeomFill_TrihedronLaw.cxx`, `GeomFill_SnglrFunc.cxx`, `GeomFill_PlanFunc.cxx` | `src/trihedron/mod.rs` |
| `GeomFill/GeomFill_Frenet.cxx` | `src/trihedron/frenet.rs` |
| `GeomFill/GeomFill_Fixed.cxx`, `GeomFill_ConstantBiNormal.cxx`, `GeomFill_DraftTrihedron.cxx`, `GeomFill_DiscreteTrihedron.cxx` | `src/trihedron/simple.rs` |
| `GeomFill/GeomFill_CorrectedFrenet.cxx` | `src/trihedron/corrected_frenet.rs` |
| `GeomFill/GeomFill_Darboux.cxx` | `src/trihedron/darboux.rs` |
| `GeomFill/GeomFill_GuideTrihedronAC.cxx`, `GeomFill_GuideTrihedronPlan.cxx` | `src/trihedron/guide.rs` |
| `GeomFill/GeomFill_LocationLaw.cxx`, `GeomFill_CurveAndTrihedron.cxx` | `src/location/mod.rs` |
| `GeomFill/GeomFill_Tensor.cxx`, `GeomFill_FunctionDraft.cxx`, `GeomFill_LocationDraft.cxx` | `src/location/draft.rs` |
| `GeomFill/GeomFill_SectionLaw.cxx`, `GeomFill_UniformSection.cxx`, `GeomFill_EvolvedSection.cxx` | `src/section/mod.rs` |
| `GeomFill/GeomFill_NSections.cxx` | `src/section/nsections.rs` |
| `GeomFill/GeomFill_SweepFunction.cxx`, `GeomFill_Sweep.cxx` | `src/sweep.rs` |
| `Approx/Approx_SweepFunction.cxx`, `Approx_SweepApproximation.cxx` (private helper) | `src/sweep_approx.rs` |
| `GeomConvert/GeomConvert_ApproxCurve.cxx` (private helper) | `src/geom_convert_approx.rs` |
| `PLib::EvalLagrange` (private helper) | `src/plib.rs` |
| `GeomLib::Inertia` / `AxeOfInertia` (private helper) | `src/trihedron/inertia.rs` |
| `CSLib` copy (private helper) | `src/trihedron/cslib.rs` |

## How bit-identity is kept

- Exact `gp_Vec::SetLinearForm` grouping via `occt_gp::Vec3::set_linear_form_*` in `CorrectedFrenet::d1/d2` and `GuideTrihedronAC::d2`.
- Left-associative scalar-vector-dot product ordering in `GuideTrihedronAC::d2`: `N2To * TG * DTG` evaluates as `(TG * N2To).dot(DTG)` rather than `N2To * TG.dot(DTG)`.
- Exact operand grouping for `d2u * dx * dx`, `2 * d2uv * dx * dy`, and `d2v * dy * dy` in `Darboux::d1/d2`.
- Exact `f_deriv` and `d_deriv` grouping matching `GeomFill_Frenet.cxx` / `GeomFill_ConstantBiNormal.cxx`.
- `AdvApprox_PrefAndRec` default weight `5.0` in `SweepApproximation::perform`.
- In golden tests, pre-normalized unit directions from JSON are loaded via `Dir::from_xyz_unchecked` and single-direction `gp_Ax2(loc, dir)` uses `Ax2::from_pnt_dir` to avoid re-orthogonalization drift.

## Exceptions and the release build

OCCT exceptions (`Standard_ConstructionError`, `Standard_OutOfRange`, `Standard_DomainError`, `Standard_NoSuchObject`, `StdFail_NotDone`, `Standard_NotImplemented`) map to `occt_geomfill::Error` variants returned via `Result<T>`. `Law_BSpline::MovePointAndTangent` and `AppSurf::PerformSmoothing` return `Err(Error::NotImplemented)`.

## Faithful quirks

- `GeomFill_BezierCurves.cxx:407` and `GeomFill_BSplineCurves.cxx:533`: in `CurvedStyle` when `CC1->EndPoint() == CC2->StartPoint()`, OCCT reverses the caller's `C1` instead of the local copy `CC1`.
- `AppBlend_AppSurf::Curves2dShape` returns `tabPoles->ColLength()` (`nb_u_poles`) instead of `nb_v_poles`.
- `AppBlend_AppSurf::Perform(..., SpApprox=false)` leaves `tol3dreached`/`tol2dreached` at `0.0`.
- `GeomFill_Frenet::Init`: `Average` is not reset to `0` between C2 intervals.
- `GeomFill_GuideTrihedronPlan::D2`: always returns `false` (`None`) after calling `frenet->D2`.
- `GeomFill_CurveAndTrihedron::GetAverageLaw` and `GeomFill_LocationDraft::GetAverageLaw` call `AM.SetCols(V1, V2, V3)` while `D0`/`D1`/`D2` call `M.SetCols(V2, V3, V1)`.
- `GeomFill_SweepFunction::SetInterval` (`GeomFill_SweepFunction.cxx:308-309`) computes `uf = myf + (First - myf) * myRatio` using `myf` instead of `myfOnS`.
- `GeomFill_NSections::BarycentreOfSurf` (`GeomFill_NSections.cxx:805-813`) does not reset `U` inside the `V` loop.
- `Law_Interpolate.cxx:61`: `BuildParameters` quirk preserved (0-based equivalent matches default lower=1).

## OCCT undefined behaviour excluded from the goldens

None found. All 4 oracle binaries (`geomfill_law`, `geomfill_fill`, `geomfill_trihedron`, `geomfill_sweep`) were compiled with `-O1 -g -fsanitize=address -fno-omit-frame-pointer` and run with `ASAN_OPTIONS=detect_leaks=0`:

- `geomfill_law`: OK
- `geomfill_fill`: OK
- `geomfill_trihedron`: OK
- `geomfill_sweep`: OK

## Private helpers (follow-ups for upstream crates)

- `src/plib.rs` (`eval_lagrange`): belongs in `occt-bspl`.
- `src/geom_convert_approx.rs` (`GeomConvert_ApproxCurve`): belongs in `occt-projapprox` or `occt-convert`.
- `src/trihedron/cslib.rs`: private copy of `occt-geom`'s `offset_surface/cslib.rs` (make `pub` in `occt-geom` or move to `occt-gp`).
- `src/trihedron/inertia.rs` (`GeomLib::Inertia` / `AxeOfInertia`): belongs in `occt-approx2::geomlib`.
- `src/sweep_approx.rs` (`Approx_SweepFunction`, `Approx_SweepApproximation`): belongs in `occt-approx2`.

## Tests and agreement

| Golden | Size | Cases | Values compared | Bit-identical | Worst ULPs | Errors agreed |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| `goldens/geomfill_law.json` | 740 KB | 686 | 28,338 | 28,338 (100.00%) | 0 | 6 |
| `goldens/geomfill_fill.json` | 340 KB | 164 | 13,296 | 13,296 (100.00%) | 0 | 1 |
| `goldens/geomfill_trihedron.json` | 401 KB | 74 | 20,349 | 20,349 (100.00%) | 0 | 1 |
| `goldens/geomfill_sweep.json` | 111 KB | 25 | 7,644 | 7,644 (100.00%) | 0 | 3 |
| **Total** | **1.59 MB** | **949** | **69,627** | **69,627 (100.00%)** | **0** | **11** |

Coverage includes: all `Law` classes and utilities; `AppSurf`, `Filling`/`Stretch`/`Coons`/`Curved`, `BezierCurves`, `BSplineCurves`, `Profiler`, `Generator`; all 9 `TrihedronLaw`s on lines, circles, 3D helix BSplines, inflection BSplines, cylinder/sphere surfaces, and guide curves; `CurveAndTrihedron`, `LocationDraft` (with plane stop surface intersection, `HInter` + `NewtonFunctionSetRoot` + `Gauss` + `Tensor`), `UniformSection`, `EvolvedSection` (`Law_Linear`, `Law_S`), `NSections`, `Sweep` analytic KParts (cylinder, plane, torus, revolution line), and `Sweep` `BuildAll` (3D helix, inflection BSpline, evolved section, and closed periodic BSpline spine).

## Benchmarks

Pair: `oracle/geomfill_bench.cpp` and `crates/occt-geomfill/examples/bench.rs` (splitmix64 seed `0x9f11`, `N = 32`, single thread, best of 5 runs). All 7 checksums match to all 18 digits.

| Op | Rust (ns/op) | OCCT (ns/op) | OCCT / Rust | Checksum |
| --- | ---: | ---: | ---: | --- |
| `law_bspline_d2` | 37 | 43 | 1.16× | `2.56804353073466737e+04` |
| `filling_coons` | 81 | 210 | 2.59× | `-8.52212327311896729e+01` |
| `frenet_d2` | 156 | 161 | 1.03× | `-1.04461528431897077e+04` |
| `corr_frenet_d2` | 525 | 432 | 0.82× | `-8.73097375103295963e+03` |
| `nsections_d2` | 833 | 844 | 1.01× | `9.60000000000289947e+03` |
| `sweep_kpart_cyl` | 2,345 | 2,396 | 1.02× | `3.16969445820797373e+04` |
| `sweep_all_frenet` | 193,298 | 170,037 | 0.88× | `2.05331548098697823e+02` |

Note: run while concurrent agent builds may add background noise.

## Not ported / gaps and follow-ups

- `GeomFill_RuledGenerator` does **not** exist in OCCT 8.0.2.
- Deferred from `GeomFill` (not yet needed by core sweep/loft foundation): `GeomFill_Pipe`, `GeomFill_SectionPlacement`, `GeomFill_LocationGuide`, `GeomFill_FunctionGuide`, `GeomFill_ConstrainedFilling`, `GeomFill_Gordon`, `GeomFill_NetworkSurface`, `GeomFill_CircularBlendFunc`, `GeomFill_CoonsAlgPatch`, `GeomFill_TgtOnCoons`, `GeomFill_Boundary*`.
- `GeomFill_Sweep::BuildAll`: `myForceApproxC1` post-pass (`GeomConvert_ApproxSurface`) is not yet ported; `GeomFill_Sweep::BuildProduct` is commented out in OCCT 8.0.2 itself.
- `Law_BSpline::MovePointAndTangent` requires `BSplCLib::MovePointAndTangent` in `occt-bspl`.
- `AppSurf::PerformSmoothing` requires `AppDef_Variational` (not yet ported).
- `GeomFill_CorrectedFrenet::InitInterval` computes `LengthMin` by sampling 11 points on `SnglrFunc` instead of `BndLib_Add3dCurve` (agreed 0 ULPs on all golden cases; switch to `BndLib_Add3dCurve` if a future test hits a discrepancy).
- Commit history: `d18701e` (scaffold), `21db867` (Law), `7767216` (AppBlend/Filling/Curves/Profiler/Generator), `85b0234` (TrihedronLaw), `aadadd1` (Location/Section/NSections/Sweep), plus the final docs/bench/clippy commit.
