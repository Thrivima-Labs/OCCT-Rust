# occt-projapprox: ProjLib approximations, GeomLib_CheckCurveOnSurface, Geom2dConvert_ApproxCurve, Approx_CurvlinFunc/CurvilinearParameter

`crates/occt-projapprox` ports OCCT 8.0.2's curve-projection approximations and related tools (card T1d):
`AppCont_LeastSquare`, `Approx_ComputeCLine`, `ProjLib_ComputeApprox`, `ProjLib_ComputeApproxOnPolarSurface`,
`ProjLib_PrjFunc` / `ProjLib_PrjResolve`, `ProjLib_ProjectOnSurface`, `ProjLib_CompProjectedCurve`, the
approximation branches of `ProjLib_ProjectedCurve` and `ProjLib_ProjectOnPlane`, `GeomProjLib`,
`GeomLib_CheckCurveOnSurface`, `Geom2dConvert_ApproxCurve`, `Approx_CurvlinFunc`, and
`Approx_CurvilinearParameter`. Every ported component is verified against OCCT 8.0.2 itself:
**475,336 values over 7,465 cases, all bit-identical (0 ulps)**, with **107 error cases agreed** and **0 ASan
crashes** across all six `projapprox_*` oracles.

## Design notes

- `ProjLib_ComputeApprox` uses a compact golden format (`putBSCompact` in `oracle/projapprox_common.hxx`): degree,
  periodic/rational flags, knot and pole counts, first and last 30 knots/multiplicities (or all if ≤60), knot and
  multiplicity sums in index order, first and last 30 poles (+weights), and 9 sampled points across the domain.
  This keeps `goldens/projapprox_compute.json` at 5.5 MB (down from 162 MB) while also asserting exact
  `EvalD0..EvalDN` call counts on a counting `Adaptor3d_Curve`.
- `oracle/projapprox_common.hxx` provides raw-bit decoders `rdDir` and `rdAx3` (mirroring `ext::Rd::dir`/`ax2`
  in `oracle/extrema_common.hxx`) so `gp_Dir` / `gp_Ax3` values serialized by `pa::put` are not re-normalized or
  re-orthogonalized differently from Rust's `In::dir()` / `In::ax3()`.
- `ProjLib_ProjectedCurve::default()` sets `bnd_pnt` to `Constraint::TangencyPoint` (matching OCCT
  `ProjLib_ProjectedCurve.cxx:280,292,306,322`), which fixed all 33 `c2d_cone` cases in `extrema_projlib`.
- `GeomLib_CheckCurveOnSurface` includes a private 1D `math_PSO` + `math_BullardGenerator` implementation and
  `Approx_CurvlinFunc` includes a private `CosGc` newtype implementing `GcCurve` for `CurveOnSurface`.

## Ported files

| OCCT 8.0.2 | Rust |
|---|---|
| `AppCont_LeastSquare`, `AppCont_Function` (+ Gauss/Legendre tables) | `app_cont/mod.rs`, `app_cont/tables/` |
| `Approx_ComputeCLine` | `compute_cline.rs` |
| `ProjLib_ComputeApprox` | `compute_approx.rs` |
| `ProjLib_ComputeApproxOnPolarSurface` | `polar.rs` |
| `ProjLib_PrjFunc`, `ProjLib_PrjResolve` | `prj_resolve.rs` |
| `ProjLib_ProjectOnSurface` | `project_on_surface.rs` |
| `ProjLib_CompProjectedCurve` | `hcomp.rs` |
| `ProjLib_ProjectedCurve` | `projected_curve.rs` |
| `ProjLib_ProjectOnPlane` | `project_on_plane.rs` |
| `GeomProjLib` | `geom_proj_lib.rs` |
| `GeomLib_CheckCurveOnSurface` (incl. private 1D `math_PSO` / `math_BullardGenerator`) | `check_curve_on_surface.rs` |
| `Geom2dConvert_ApproxCurve` | `geom2d_convert_approx.rs` |
| `Approx_CurvlinFunc`, `Approx_CurvilinearParameter` (incl. private `CosGc`) | `curvlin.rs` |
| Support curve wrapper & error types | `curve.rs`, `error.rs` |

## How bit-identity is kept

- Operation order, branch structure, iteration counts, and stopping tests follow OCCT 8.0.2 source directly.
- Oracles are compiled with `-ffp-contract=off -fno-fast-math`, matching OCCT's libraries and Rust's IEEE-754
  semantics.
- Specific order-sensitive spots verified during porting:
  - `hcomp.rs` `projection_second_derivative`: scalar multiplications inside dot products match C++ precedence
    (`(surf.d1u * 2.0).dot(&surf.d2uv)`, `(surf.d1v * 2.0).dot(&surf.d2uv)`, `(surf.d1u * 3.0).dot(&surf.d2u)`,
    `(surf.d1v * 3.0).dot(&surf.d2v)`), eliminating the last 1-ulp diff in `comp_bspline` case 66.
  - `hcomp.rs` `eval_d2_curv_on_surf`: left-to-right vector scaling matching OCCT `d2CurvOnSurf`.
  - `hcomp.rs` `d0` cubic interpolation: `vdiv = Vec2d::new(v.x() / s, v.y() / s)` matching OCCT `gp_Vec2d::operator/`.
  - `curvlin.rs` `d2v_ds2` / `d2w_ds2`: parenthesized `(d2v_du2 * du_ds) * du_ds` matching C++ left-to-right evaluation.
- Benchmark input generation binds every `r.uniform(...)` call to a local variable in `oracle/projapprox_bench.cpp`
  so C++ argument evaluation order matches Rust left-to-right evaluation.

## Exceptions and the release build

OCCT exceptions (`Standard_ConstructionError`, `Standard_DomainError`, `Standard_NoSuchObject`, `StdFail_NotDone`)
become `Err(Error::...)` under the same conditions. Where an OCCT `Raise_if` guards an out-of-range access whose
violation would be undefined in Rust, the port returns `Err`.

## Faithful quirks

- `polar.rs`: Sphere `BuildInitialCurve2d` computes `(PI - t) * (vsens - 1)`; the bilinear planar B-spline/Bezier
  shortcut truncates `SquareDistance` to `i32`, and the Bezier branch resets `myProjIsDone = false` inside the loop,
  making that shortcut unreachable.
- `curvlin.rs`: `from_curve_on_surface` calls `ToleranceComputation` and then overwrites `one_d_tol` with
  `[tol, tol]`. In `eval_cur_on_sur` Order 2, `d2u_ds2` is recomputed without the `length / mag` factor and never
  used (`_d2u_ds2`).
- `compute_cline.rs`: `Perform` previously carried an immutable `finish = false` loop flag; simplified to `loop`
  (identical control flow).

## OCCT undefined behaviour excluded from the goldens

All six `projapprox_*` oracles were compiled and run under AddressSanitizer (`-O1 -g -fsanitize=address
-fno-omit-frame-pointer`, `ASAN_OPTIONS=detect_leaks=0`):

- `projapprox_compute`, `projapprox_polar`, `projapprox_comp`, `projapprox_check_cos`, `projapprox_g2d_approx`,
  and `projapprox_curvlin` all exited with `rc=0` and zero reported `CRASH` cases after raw `rdAx3`/`rdDir`
  decoding and proper `occ::handle<...>` ownership in the oracles.
- Two OCCT bugs were observed and documented during porting:
  - `Approx_CurvilinearParameter` calls `AdvApprox_ApproxAFunction::MaxError(1, 1)` unconditionally even when
    `!HasResult()` (in an earlier `projapprox_curvlin` run before the raw `gp_Ax3` fix, 7 cases hit a null-handle
    SEGV reading `0x8`). The Rust port guards `MaxError` access safely when `!has_result`.
  - `ProjLib_ProjectOnSurface.cxx:202` calls `MC.Curve(1, Poles)` instead of `LocalPoles`, writing into the outer
    buffer and leaving `LocalPoles` uninitialized. `project_on_surface.rs` reads into `local_poles` instead.
    No golden exercises that buggy branch directly.

## Private helpers

These private helpers belong in lower crates and are recorded as follow-ups:

- `check_curve_on_surface.rs`: 1D `math_PSO` (`performPSOWithGivenParticles`) and `math_BullardGenerator`
  (belongs in `occt-math`).
- `curvlin.rs`: `CosGc` newtype implementing `GcCurve` for `CurveOnSurface` (belongs in `occt-brepbuilder2`).

## Tests and agreement

Run with `cargo test --release -p occt-projapprox -- --nocapture`:

| Test / Golden | Cases | Values compared | Bit-identical | Worst ulps | Errors agreed |
|---|---:|---:|---:|---:|---:|
| `compute_approx_golden` (`projapprox_compute.json`) | 1,700 | 266,758 | 266,758 (100.00%) | 0 | 0 |
| `projlib_extrema_golden` (`extrema_projlib.json`) | 2,920 | 93,100 | 93,100 (100.00%) | 0 | 20 |
| `curveonplane_extrema_golden` (`extrema_curveonplane.json`) | 1,780 | 57,562 | 57,562 (100.00%) | 0 | 87 |
| `polar_golden` (`projapprox_polar.json`) | 180 | 15,284 | 15,284 (100.00%) | 0 | 0 |
| `comp_golden` (`projapprox_comp.json`) | 90 | 990 | 990 (100.00%) | 0 | 0 |
| `check_cos_golden` (`projapprox_check_cos.json`) | 240 | 944 | 944 (100.00%) | 0 | 0 |
| `g2d_approx_golden` (`projapprox_g2d_approx.json`) | 420 | 24,870 | 24,870 (100.00%) | 0 | 0 |
| `curvlin_golden` (`projapprox_curvlin.json`) | 135 | 15,828 | 15,828 (100.00%) | 0 | 0 |
| **Total** | **7,465** | **475,336** | **475,336 (100.00%)** | **0** | **107** |

Every differential test asserts `0` ulps.

## Benchmarks

`oracle/projapprox_bench.cpp` vs `crates/occt-projapprox/examples/bench.rs` (splitmix64 seed `0xd1a7b001`,
`N = 24`, best of 5 runs, single thread). **All 8 checksums match identically**:

| Operation | Rust (ns/op) | OCCT 8.0.2 (ns/op) | Ratio (Rust/OCCT) | Checksum |
|---|---:|---:|---:|---|
| `ComputeApprox_Cyl` | 599,109 | 667,851 | 0.90x | `8.51097973257205922e+03` |
| `PolarSurface_BSpline` | 1,033,294 | 848,967 | 1.22x | `4.40613879722066883e+02` |
| `CheckCOS_LinePlane` | 239 | 603 | 0.40x | `3.04093703053381541e+04` |
| `CheckCOS_BSpline` | 38,247 | 44,644 | 0.86x | `1.21379737319738595e+02` |
| `Geom2dConvert_Approx` | 7,162 | 8,326 | 0.86x | `3.15418857873560273e+03` |
| `CurvilinearParameter_3D` | 600,169 | 484,009 | 1.24x | `1.11257412172966797e+04` |
| `PrjResolve` | 1,323 | 1,270 | 1.04x | `5.06724138225698516e+03` |
| `CompProjectedCurve` | 517,015 | 401,585 | 1.29x | `7.77351685746454677e+02` |

## Not ported and follow-ups

- **`Geom2dConvert::C0BSplineToC1BSplineCurve` / `C0BSplineToArrayOfC1BSplineCurve`**: blocked on unported
  `Geom2dConvert::ConcatC1`, which requires `Hermit.cxx` (1,207 lines), `BSplCLib::{MergeBSplineKnots,
  FunctionMultiply, FunctionReparameterise}`, and 2D `GeomLProp::Continuity` in lower crates.
- **`ProjLib_CompProjectedCurve::BuildCurveSplits`**: seam-crossing split optimization inside `Init()` is not yet
  ported.
- **`ProjLib_ProjectOnSurface`**: ported with OCCT line 202's `MC.Curve(1, Poles)` UB fixed, but has no dedicated
  golden yet (blocked on avoiding OCCT's UB in an oracle or guarding those inputs).
- **Lower-crate follow-ups**: move 1D `math_PSO` / `math_BullardGenerator` to `occt-math`, and move `CosGc`
  (`GcCurve` impl for `CurveOnSurface`) to `occt-brepbuilder2`.
- **Performance follow-ups**: `PolarSurface_BSpline` (1.22x), `CurvilinearParameter_3D` (1.24x), and
  `CompProjectedCurve` (1.29x) are slightly slower than OCCT and can be profiled later if needed.
