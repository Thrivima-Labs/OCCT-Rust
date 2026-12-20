# occt-geomint: ApproxInt, GeomInt (WLApprox, LineConstructor, LineTool, IntSS), GeomAPI_IntSS (card T6b)

`crates/occt-geomint` ports OCCT 8.0.2's intersection-line approximation and high-level surface/surface intersection layer: `ApproxInt` (`KnotTools`, `SvSurfaces` for both `ImpPrm` and `PrmPrm`, `MultiLine`, `Approx` as `GeomInt_WLApprox`), `GeomInt` (`AdjustPeriodic`, `ParameterAndOrientation`, `LineConstructor`, `LineTool`, `IntSS` including pcurves, `TreatRLine`, `BuildPCurves`, `TrimILineOnSurfBoundaries`, `MakeBSpline`/`MakeBSpline2d`), and `GeomAPI_IntSS`. Every compared result matches OCCT 8.0.2 bit for bit: **84,131 values compared, 84,131 bit-identical (100.00%), worst 0 ulps**, with **10/10 error cases agreed**, **0 gaps**, and **10/10 differential tests passing** (`cargo test --release -p occt-geomint`, < 0.5 s). `cargo clippy -p occt-geomint --all-targets -- -D warnings` is clean (0 warnings). All three oracles run clean under AddressSanitizer.

## Design notes

- `GeomInt_WLApprox` reuses `occt-approx`'s generic `BSplComputeLine` (for `< 5` points) and `ComputeLine` (for `>= 5` points) plus `mcurves_to_bspcurve`. Because `ComputeLine::value` returns a shared reference, `WLApprox::build_curve` clones each `MultiCurve`, applies the reverse translation offset (`transform` / `transform2d`), and joins the cloned sequence via `mcurves_to_bspcurve` — no edits to `occt-approx` were needed.
- `ApproxInt_SvSurfaces` is an enum (`SvSurfaces::ImpPrm` / `SvSurfaces::PrmPrm`) shared among derived `MultiLine` instances via `Rc<RefCell<SvSurfaces>>`, matching OCCT's raw pointer sharing and preserving the two-entry exact-parameter cache.
- Because `occt_approx::line_tool::MultiLineTool` methods cannot return `Result`, any error raised inside `SvSurfaces` is stored in a shared `Rc<Cell<Option<Error>>>` slot on `MultiLine` and checked immediately after `perform` (`take_error`).
- `GeomInt_IntSS::LineConstructor` takes the loaded `TopolTool` and `Surface` references directly in `perform(...)` rather than storing borrowed lifetimes on the struct.
- In `GeomInt_IntSS`, `sline_s1`/`sline_s2` store `Option<HCurve2d>` alongside `sline`. `GeomInt::AdjustPeriodic` uses `x.trunc()` matching C `modf`.

## Ported files

| OCCT 8.0.2 | Rust |
|---|---|
| `ApproxInt_KnotTools.{hxx,cxx}` | `knot_tools.rs` |
| `ApproxInt_SvSurfaces.{hxx,cxx}`, `ApproxInt_ImpPrmSvSurfaces.gxx`, `ApproxInt_PrmPrmSvSurfaces.gxx` | `sv_surfaces.rs` |
| `ApproxInt_MultiLine.gxx`, `ApproxInt_MultiLineTool.lxx` | `multi_line.rs` |
| `ApproxInt_Approx.gxx`, `GeomInt_WLApprox.{hxx,_0.cxx}` | `wl_approx.rs` |
| `GeomInt.{hxx,cxx}`, `GeomInt_ParameterAndOrientation.{hxx,cxx}` | `geom_int.rs` |
| `GeomInt_LineConstructor.{hxx,lxx,cxx}` | `line_constructor.rs` |
| `GeomInt_LineTool.{hxx,cxx}` | `line_tool.rs` |
| `GeomInt_IntSS.{hxx,lxx,cxx,_1.cxx}` | `int_ss.rs` |
| `GeomAPI_IntSS.{hxx,lxx}` | `geom_api_int_ss.rs` |
| `GeomLib_CheckBSplineCurve.{hxx,cxx}`, `GeomLib_Check2dBSplineCurve.{hxx,cxx}` (private) | `check_bspline.rs` |
| `PLib::EvalLagrange` (private copy of `occt-approx/src/plib_ext.rs`) | `plib.rs` |

The remaining `GeomInt_*OfWLApprox*` `.hxx`/`.cxx` files are template instantiations of `AppParCurves`, `AppDef`, and `Approx` already ported generically in `occt-approx`.

## How bit-identity is kept

- Operation order, branches, tolerances, and constants (`RATIO_TOL = 1.5`, `MIN_NB_POINTS_FOR_APPROX = 5`, `SIN_COEFF2`, `MAX_PNT_COEFF = 15`, `TOLTANGENCY = 1e-10`, `Tol = 35 * PConfusion`, `myTolApprox = 1e-7`, `aTolSS = 2e-7`) match OCCT verbatim.
- `cmax` / `cmin` preserve `std::max` / `std::min` NaN semantics (`if b > a { b } else { a }`).
- Oracles serialize exact `gp_Ax3` frames (`o`, `n`, `x`, `y` for 3-arg constructors; `o`, `n` for 2-arg constructors) and tests reconstruct directions with `Dir::from_xyz_unchecked` / `Dir2d::from_xy_unchecked` so IEEE rounding from re-normalization/re-orthogonalization does not perturb `gp_Ax3` frames by 1 ulp before calling the algorithm.
- Oracles compile with `-ffp-contract=off -fno-fast-math` and serialize doubles with `%.17g`.

## Exceptions and the release build

- Inline `.lxx` checks remain active in OCCT release (`-DNo_Exception`) and match `Err`:
  - `GeomInt_IntSS::NbBoundaries()` before `Perform` → `Err(Error::NotDone)`.
  - `GeomInt_LineConstructor::NbParts()` / `Part()` before `Perform` → `Err(Error::NotDone)`.
- `.cxx` `Raise_if` checks are compiled out in OCCT release (`-DNo_Exception`) and segfault on null dereference in `GeomInt_IntSS::{Line, Boundary, HasLineOnS1, HasLineOnS2, LineOnS1, LineOnS2}`. The port keeps all of these checks as `Err(Error::NotDone / OutOfRange)`; `oracle/geomint_intss.cpp` records `"e":1` explicitly for those 7 cases per `docs/PORTING-GUIDE.md` §4.

## Faithful quirks

- `ImpPrmSvSurfaces::compute` (`implicit_first == false`): OCCT writes `MyParOnS2.SetCoord(tu2, tu2)` (typo using `tu2` for both coordinates), so the cache only hits when `v2 == u2`. Kept in `sv_surfaces.rs`.
- `MultiLine::build_curvature` preserves the previous Lagrange `Res[21]` entries across failed evaluations (zero-initialized on entry rather than uninitialized stack memory).
- `WLApprox::set_parameters` divides `Tol3d` and `Tol2d` by `RATIO_TOL = 1.5`, and `tol_reached3d()` / `tol_reached2d()` multiply back by `1.5`.
- `WLApprox::perform_line` inserts a midpoint knot `(indicemax - indicemin) / 2` when `myKnots.len() == 2 && indicemax - indicemin > 2 * myNbPntMax`.
- `LineConstructor::perform` keeps OCCT's `Plane` vs `SurfaceOfExtrusion`/`SurfaceOfRevolution` duplicate-endpoint collapsing block.
- `LineConstructor::treat_circle` uses `TolPC = 1000 * PConfusion` for duplicate rejection and rejects circles/ellipses with radius `< tol3d`.
- `IntSS::make_curve` enforces `anApprox = false, anApprox1/2 = true` when either surface is a `Plane`, approximating in 2D and lifting the resulting poles to 3D with `ElSLib::plane_value`.
- `IntSS::make_curve` closes nearly-closed walking curves (`sp.square_distance(ep) < 2 * Epsilon(max(|sp|^2, |ep|^2))`) by averaging the endpoints, and drops 2-pole degree-1 degenerate curves.

## OCCT undefined behaviour excluded from the goldens

ASan runs (`-O1 -g -fsanitize=address`) pass with exit 0 on all three oracles (`geomint_approx`, `geomint_intss`, `geomint_lc`). Two OCCT crashes were found and kept out of the goldens:

1. `GeomInt_WLApprox::buildCurve` dereferences a null pointer (`myKnots(0)`) if all three flags `ApproxXYZ`, `ApproxU1V1`, and `ApproxU2V2` are `false` (`BuildKnots` returns an empty knot array). Fixed in `oracle/geomint_approx.cpp` by ensuring at least one flag is true (as `GeomInt_IntSS` always does).
2. `GeomInt_IntSS::{HasLineOnS1, HasLineOnS2, Line, Boundary, LineOnS1, LineOnS2}` segfault on null dereference when called before `Perform` in release OCCT (`-DNo_Exception`). The port returns `Err`.

## Private helpers that belong in other crates

- `plib.rs` (`PLib::EvalLagrange`): copy of `occt-approx`'s private `plib_ext.rs`; belongs in `occt-bspl`.
- `check_bspline.rs` (`GeomLib_CheckBSplineCurve`, `GeomLib_Check2dBSplineCurve`): belongs in `occt-approx2` / `GeomLib`.

## Tests and agreement

Goldens in `goldens/`: `geomint_approx.json` (9.4 MB), `geomint_intss.json` (1.2 MB), `geomint_lc.json` (7.0 KB).

| Test / golden | What | Cases | Values compared | Bit-identical | Worst ulps | Errors agreed | Gaps |
|---|---|---:|---:|---:|---:|---:|---:|
| `approx::adjust_periodic_matches_occt` | `GeomInt::AdjustPeriodic` | 60 | 120 | 120 (100.00%) | 0 | 0 | 0 |
| `approx::check_bspline_matches_occt` | `GeomLib_Check(2d)BSplineCurve::FixTangent` | 80 | 1,229 | 1,229 (100.00%) | 0 | 0 | 0 |
| `approx::wl_approx_line_matches_occt` | `GeomInt_WLApprox::Perform(WL)`, `DefineParType` | 60 | 2,983 | 2,983 (100.00%) | 0 | 0 | 0 |
| `approx::wl_approx_surf_matches_occt` | `GeomInt_WLApprox::Perform(S1,S2,WL)` (`cyl/cyl`, `pln/bez`, `sph/bspl`, `bez/bez`, `bspl/bspl`) | 40 | 20,189 | 20,189 (100.00%) | 0 | 0 | 0 |
| `intss::trim_iline_matches_occt` | `GeomInt_IntSS::TrimILineOnSurfBoundaries` | 30 | 168 | 168 (100.00%) | 0 | 0 | 0 |
| `intss::build_pcurves_tiny_matches_occt` | `GeomInt_IntSS::BuildPCurves` (range `1e-10`) | 15 | 105 | 105 (100.00%) | 0 | 0 | 0 |
| `intss::geomapi_matches_occt` | `GeomAPI_IntSS` | 4 | 1,512 | 1,512 (100.00%) | 0 | 0 | 0 |
| `intss::errors_and_start_point_match_occt` | `IntSS` start-point `Perform` (in/out of domain) + error cases | 12 | 311 | 311 (100.00%) | 0 | 10 | 0 |
| `intss::intss_matches_occt` | `GeomInt_IntSS` end-to-end (analytic, tangent, near-tangent, trimmed, periodic/seam, bezier, bspline, pcurves) | 69 | 57,428 | 57,428 (100.00%) | 0 | 0 | 0 |
| `lc::line_constructor_and_tool_match_occt` | `GeomInt_LineConstructor` + `GeomInt_LineTool` (`FirstParameter`, `LastParameter`, `DecompositionOfWLine`) | 13 | 86 | 86 (100.00%) | 0 | 0 | 0 |
| **Total** | | **383** | **84,131** | **84,131 (100.00%)** | **0** | **10** | **0** |

## Benchmarks

`oracle/geomint_bench.cpp` vs `crates/occt-geomint/examples/bench.rs` (splitmix64 seed `0x6E01BEEF`, single-threaded, best of 5). Checksums are equal on all 6 rows.

| Benchmark | OCCT (ns/op) | Rust (ns/op) | Rust / OCCT | Checksum |
|---|---:|---:|---:|---:|
| `intss_plane_sphere` | 7,238.3 | 5,649.0 | 0.78× | `-3.400000000000e+02` |
| `intss_cyl_cyl` | 3,681,949.5 | 4,425,240.7 | 1.20× | `8.704178972969e+03` |
| `intss_plane_bezier` | 2,399,773.6 | 2,795,545.8 | 1.16× | `7.838615928312e+03` |
| `intss_bezier_bezier` | 6,042,591.5 | 6,606,887.4 | 1.09× | `5.725174473494e+02` |
| `wl_approx_line` | 61,373.5 | 83,546.4 | 1.36× | `1.150000198150e+03` |
| `wl_approx_cyl_cyl` | 728,732.8 | 908,421.7 | 1.25× | `1.980000002293e+03` |

`intss_plane_sphere` is 1.28× faster than OCCT. The walking/approximation paths are 1.09–1.36× OCCT's time, largely inheriting `occt-approx`'s untuned least-squares overhead (1.31–1.89×).

## Not ported and follow-ups

- **Resolved:** the 4 `IntSS` pcurve gaps (`pln_cyl_ell`, `cyl_cyl_eq`, `sph_sph`, `trim_pln_cyl_seam`) were closed by switching `int_ss.rs` from `occt_extrema::geom_proj_lib` to `occt_projapprox::geom_proj_lib` (+1,071 values compared, all 69/69 cases bit-identical at 0 ulps).
- **`surface_to_hsurface` for swept surfaces** (`SurfaceOfLinearExtrusion`, `SurfaceOfRevolution`): `TreatRLine` returns `NotImplemented` when it needs `GeomAdaptor::MakeSurface` on a swept adaptor.
- **Direct unit oracle coverage**: `TreatRLine` on restriction lines, `LineConstructor` on `Restriction`/`Analytic` lines, and `ApproxInt_KnotTools` with long/sharp-turn synthetic inputs are implemented and used internally where reached, and would benefit from dedicated direct golden cases.
- **Layering cleanup**: move `plib.rs` (`PLib::EvalLagrange`) to `occt-bspl`, and `check_bspline.rs` (`GeomLib_Check(2d)BSplineCurve`) to `occt-approx2` / `GeomLib`.
- **Speed**: closing `occt-approx`'s least-squares overhead and enabling fat LTO will bring `wl_approx_*` and `intss_*` walking paths to parity or faster than OCCT.
