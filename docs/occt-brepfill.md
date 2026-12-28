# occt-brepfill

Port of OCCT 8.0.2 `ModelingAlgorithms/TKBool/BRepFill` (sweeps & lofts) and `ModelingAlgorithms/TKOffset/BRepOffsetAPI/{MakePipe, MakePipeShell, ThruSections}`. Across 38 deterministic differential cases in `goldens/brepfill.json` (92.7 KB, including full `.brep` text), **38 / 38 pass (100%)**: `ComputeACR` is **0 ULPs**, 3 smooth lofts (`thru_smooth_shell_3circles`, `thru_smooth_solid_3circles`, `thru_smooth_solid_3rects`) and `pipe_line_vertex` are **0 ULPs** with `0.00e0` Hausdorff distance, worst Hausdorff distance across all 38 shapes is **`2.06e-14`**, worst relative volume error is **`4.44e-16`**, relative area error is **`0.00e0`** on every case, and all **4 error cases agree**. The C++ oracle passes AddressSanitizer (`-O1 -g -fsanitize=address -ffp-contract=off -fno-fast-math`, `ASAN_OPTIONS=detect_leaks=0`) with zero findings and produces byte-identical JSON to `-O2`. `cargo clippy -p occt-brepfill --all-targets -- -D warnings` passes with 0 warnings and 0 errors. The benchmark pair matches checksums to all 16 digits (`8342.090429285754`) at **1.23× OCCT speed** (`149.214 ms` vs `183.538 ms`).

## Ported files

| OCCT 8.0.2 source | Rust module |
| --- | --- |
| `BRepFill/BRepFill_{TransitionStyle,TypeOfContact,ThruSectionErrorStatus}.hxx`, `BRepBuilderAPI_{PipeError,TransitionMode}.hxx` | `src/enums.rs` |
| `BRepFill/BRepFill.{hxx,cxx}` | `src/brep_fill.rs` |
| `BRepFill/BRepFill_Section.{hxx,lxx,cxx}` | `src/section.rs` |
| `BRepFill/BRepFill_LocationLaw.{hxx,cxx}`, `Edge3DLaw`, `EdgeOnSurfLaw`, `DraftLaw`, `ACRLaw` | `src/location_law.rs` |
| `BRepFill/BRepFill_SectionLaw.cxx`, `ShapeLaw.cxx`, `NSections.cxx` | `src/section_law.rs` |
| `BRepFill/BRepFill_SectionPlacement.cxx`, `GeomFill_SectionPlacement.cxx` | `src/section_placement.rs` |
| `BRepFill/BRepFill_CompatibleWires.cxx` | `src/compatible_wires.rs` |
| `BRepFill/BRepFill_Generator.cxx` | `src/generator.rs` |
| `BRepFill/BRepFill_Sweep.{hxx,cxx}` | `src/sweep.rs` |
| `BRepFill/BRepFill_Pipe.{hxx,cxx}` | `src/pipe.rs` |
| `BRepFill/BRepFill_PipeShell.{hxx,cxx}` | `src/pipe_shell.rs` |
| `BRepOffsetAPI/BRepOffsetAPI_MakePipe.{hxx,cxx}` | `src/api/make_pipe.rs` |
| `BRepOffsetAPI/BRepOffsetAPI_MakePipeShell.{hxx,cxx}` | `src/api/make_pipe_shell.rs` |
| `BRepOffsetAPI/BRepOffsetAPI_ThruSections.{hxx,cxx}` | `src/api/thru_sections.rs` |
| `ShapeUpgrade_RemoveLocations.cxx`, `GeomConvert_ApproxCurve.cxx`, `BRepLProp::Continuity`, `GcCurve` adapter | `src/helpers.rs` |
| Deferred stubs | `src/deferred.rs` |

## Beyond OCCT: developable loft and loft along guides

- **`api::DevelopableLoft`** (`src/transition_loft.rs`) joins the points of two planar convex sections, or a section
  and a point, that share a supporting plane. The result is their convex hull: the sheet-metal transition, where a
  corner meets a side in a flat triangle, a corner meets an arc in a cone, and parallel sides meet in a trapezoid.
  Supporting planes are labelled by the angle of the first section's outward normal, and each line, corner or arc
  owns an interval of that angle. Merging the two sections' breakpoints gives one face per interval: planes, Geom
  cones or cylinders, or rational ruled B-splines of degree (2,1), with exact pcurves and shared edges. Lines and
  circles in non-parallel planes work when each section lies strictly on one side of the other's plane.
  - Refused with reasons: more than two sections, arc facing arc in non-parallel planes (a general developable),
    other curve types, and non-convex, non-planar or crossing sections.
  - A B-spline piece wider than 90° gets one face per rational span, because GProp applies one Gauss rule across
    a double knot.
  - OCCT's `ThruSections` on the same sections pairs edges instead (square–octagon 32845.714…, 14 faces;
    square–round 33872.379…, 7 faces). The port gives the same numbers, now a golden in
    `tests/developable_loft.rs`. That file also checks the hull against closed forms, quadrature, brute-force
    hulls and polygon sandwich bounds. Each loft takes 15–285 µs, against 2.8–13 ms for the ported ruled
    `ThruSections`.
- **`api::LoftWithGuides`** (`src/guided_loft.rs`, `src/api/loft_with_guides.rs`) lofts closed section wires (a
  point at either end) along guide curves that pass through corresponding section vertices.
  - With two sections, each face is the bilinear Coons patch between two guides and the section sides; with
    straight sides that is exactly the ruled surface.
  - With more than two sections, each face is the Gordon surface L_sections + L_guides − T, the cardinal
    functions of degree min(3, m−1) summed pole by pole after degree elevation and knot insertion.
  - Guides are split and remapped affinely to meet the sections at common parameters. This leaves C0 knots
    where needed, and the geometry is unchanged.
  - Rational curves are first approximated by polynomial B-splines within the tolerance (`GeomConvert_ApproxCurve`,
    as ThruSections' EdgeToBSpline does).
  - OCCT's `GeomFill_Coons` blends poles with Hermite weights and does not reproduce a ruled surface, so it is not
    used. On single-span boundaries the faces equal OCCT's `StretchStyle` fills; the goldens are in
    `tests/loft_with_guides.rs`.
  - The two brep-bench solids, the slab pinched on four guides and the square spire, match their closed forms to
    2e-16, as do a box, a frustum, twisted prisms and analytic Gordon surfaces (1e-14). Each loft takes about
    0.3 ms.
  - Plain (non-adaptive) GProp is off by about 2e-3 on faces with an interior C0 knot; use the `*_eps` variants.

- **`ThruSections`** approximates a circle or an ellipse in its own frame, so that a turned loft has the same surfaces,
  turned. How far OCCT cuts the approximation's degree depends on the axes (`tests/turned_loft.rs`).
- **`MakePipeShell`** keeps the holes of a section that is added at a vertex of the spine
  (`tests/pipe_shell_section_with_hole.rs`).

## Not ported / deferred

- `BRepFill_AdvancedEvolved`, `BRepFill_Draft`, `BRepFill_TrimShellCorner`, `BRepFill_Filling`, `BRepFill_Evolved`, `BRepFill_OffsetWire` (BOP-dependent / secondary classes): stubbed in `src/deferred.rs` returning `Err(Error::NotImplemented(...))`.
- `BRepFill_Sweep` sharp-corner transitions `TransitionStyle::Right` and `TransitionStyle::Round` when the location law has holes (`nb_trous > 0`): return `Err(Error::NotImplemented("BRepFill_Sweep::PerformCorner (Right/Round requires BRepFill_TrimShellCorner / BOP)"))`.
- `BRepFill_ACRLaw` and `PipeShell::set_auxiliary_spine`: return `Err(Error::NotImplemented)` because `GeomFill_LocationGuide` is not yet ported in `occt-geomfill`.
- `BRepFill_EdgeOnSurfLaw` and `PipeShell::set_spine_support`: return `Err(Error::NotImplemented)` because `occt_geomfill::trihedron::Darboux` does not yet implement the `TrihedronLaw` trait.

## Design notes

- Reuses finished crates directly: `occt-geomfill` (`Sweep`, `AppSurf`, `GeomFillSectionGenerator`, `Fixed`, `Frenet`, `CorrectedFrenet`, `ConstantBiNormal`, `DiscreteTrihedron`, `LocationDraft`, `UniformSection`, `EvolvedSection`, `NSections`, `LawFunc`), `occt-brepbuilder` / `occt-brepbuilder2` (`MakeEdge`, `MakeWire`, `MakeFace`, `FindSurface`, `make_face_wire`, `AbscissaPoint`, `Substitution`, `ReShape`, `BRepCopy`, `BRepTransform`, `encode_regularity`, `same_parameter_edge_ext`), `occt-convert` (`CompCurveToBSplineCurve`), `occt-approx2` (`ApproxCurveOnSurface`, `SameParameter`, `geomlib::tools::same_range`, `ApproxAFunction`), `occt-check` (`EdgeCheck`, `WireCheck`), `occt-classify` (`SolidClassifier`), `occt-gprop`, `occt-bnd`, `occt-extrema`, `occt-extrema2`.
- `ShapeLaw::from_wire` transforms each edge curve by its cumulative `TopLoc_Location` via `tool::curve_transformed`, matching OCCT `BRep_Tool::Curve` semantics on located wires (e.g. `MakePipe` arc sweeps).
- `ThruSections` (`perform_plan`) and `Sweep` (`build_face_sweep`) call `MakeFace::surface_wire(&h_pl, w, true)` (`inside = true`), matching OCCT `BRepBuilderAPI_MakeFace(plane, wire)` default so planar cap faces always have positive signed area.
- `Sweep::check_planar_surface` ports `GeomLib_IsPlanarSurface`'s midpoint frame convention (`S->D1((u1+u2)/2, (v1+v2)/2)`) for `SurfaceOfRevolution` and `RectangularTrimmedSurface`, eliminating UV-frame rotation drift on planar annular swept faces.
- `helpers::orient_closed_solid_shell` calls `occt_classify::SolidClassifier::perform_infinite_point()` first; when `occt-classify` returns `Err(NotImplemented)` (non-analytic BSpline faces awaiting polyhedron ray-intersection or `GCPnts_QuasiUniformDeflection` in `FClass2d`), it falls back to the signed-volume divergence test (`volume_properties(solid, false, false).mass() < 0.0`).
- `pipe.rs` and `pipe_shell.rs` use `occt_brepbuilder2::modifier::api::Transform` (since `occt_brepbuilder::transform::transform` is unimplemented) and `Sweep::tapes()` (safe for vertex sweeps where `my_tapes` is empty).

## Faithful quirks

- `BRepFill_PipeShell::Set(bool IsFrenet)`: sets `myTrihedron = Frenet` in both branches while constructing `CorrectedFrenet` in the `else` branch.
- `BRepFill_CompatibleWires.cxx:1719`: `Ecur.IsSame(ECur)` typo preserved.
- `BRepFill_LocationLaw::TransformInG0Law` lines 220–225: evaluates `D0` on closed wire ends with no effect.
- `BRepOffsetAPI_ThruSections`: constructor sets `myDegMax = 8`, `Init()` sets `myDegMax = 6`.
- `BRepFill_Sweep::SetAngularControl`: clamps `max_angle` to literal `6.28` (`#[allow(clippy::approx_constant)]`).
- `BRepFill_Sweep::Perform` error mapping: `BRepFill_Pipe` rejects `Solid`/`CompSolid` profiles with `Error::Domain`.

## OCCT undefined behaviour excluded from the goldens

None in OCCT itself. During oracle development, calling `BRepFill::ComputeACR` with `NCollection_Array1<double>(1, 5)` instead of 0-based `(0, nbEdges)` triggered a heap corruption abort under `-O2` (because `ComputeACR` writes total length to `ACR(0)` without bounds checks); this was fixed in `oracle/brepfill.cpp` to use `(0, 4)`. The final oracle passes ASan (`-fsanitize=address -g -O1 -ffp-contract=off -fno-fast-math`, `ASAN_OPTIONS=detect_leaks=0`) with exit 0 and 0 bytes on stderr, producing byte-identical output to `-O2`.

## Private helpers (follow-ups for upstream crates)

- `helpers::remove_locations_compound` (`ShapeUpgrade_RemoveLocations`): belongs in `occt-brepbuilder2`.
- `helpers::GeomConvertApproxCurve` (`GeomConvert_ApproxCurve`): belongs in `occt-convert` / `occt-projapprox` (note `occt-geomfill` also carries a private copy).
- `helpers::GcBRepCurve`: `GcCurve` adapter for `BRepAdaptorCurve`; belongs in `occt-brepbuilder2`.
- `helpers::brep_lprop_continuity`: belongs in `occt-brepadaptor` / `occt-check`.
- `helpers::orient_closed_solid_shell`: signed-volume fallback becomes unnecessary once `occt-classify` ports polyhedron ray-intersection for non-analytic faces and `GCPnts_QuasiUniformDeflection` in `BRepTopAdaptor_FClass2d`.
- `sweep::check_planar_surface` (`GeomLib_IsPlanarSurface`): belongs in `occt-approx2::geomlib`.

## Tests and agreement

Golden: `goldens/brepfill.json` (92,714 bytes, 38 cases, full `.brep` text on all 3D shape cases). Run via `cargo test --release -p occt-brepfill -- --nocapture`.

| Group | Cases | Pass | Max ULPs / Hausdorff | Max vol rel | Max area rel |
| --- | ---: | ---: | --- | ---: | ---: |
| `BRepFill` (`ComputeACR`, `InsertACR`, `Face`, `Shell`) | 4 | 4 | 0 ULPs (`ComputeACR`), `0.00e0` haus (2 ULPs) | — | `0.00e0` |
| `CompatibleWires` & `Generator` | 2 | 2 | exact counts `(7,7)`, `0.00e0` haus (2 ULPs) | — | `0.00e0` |
| `ThruSections` (ruled & smooth, shell/solid, KPart, cone apex, tri-rect, open arcs) | 11 | 11 | `0` ULPs on 3 smooth cases; max `4.87e-15` haus | `0.00e0` | `0.00e0` |
| `ThruSections` error cases | 2 | 2 | exact `WrongUsage` | — | — |
| `MakePipe` (line/arc, Frenet/CorrFrenet/Discrete, face→solid, vertex→wire) | 8 | 8 | `0` ULPs (vertex), `1` ULP (line face), max `2.06e-14` haus | `0.00e0` | `0.00e0` |
| `MakePipe` error case | 1 | 1 | `Err(Domain)` agreed | — | — |
| `MakePipeShell` (CorrFrenet, Frenet, Fixed, ConstantBiNormal, multi-section 2 & 3, `SetLaw`, `Simulate`) | 9 | 9 | max `2.06e-14` haus (`0.00e0` on 3-circle multi-section) | `4.44e-16` | `0.00e0` |
| `MakePipeShell` error case | 1 | 1 | `is_ready() == false` agreed | — | — |
| **Total** | **38** | **38** | **max `2.06e-14`** | **max `4.44e-16`** | **`0.00e0`** |

## Benchmarks

Pair: `oracle/brepfill_bench.cpp` vs `crates/occt-brepfill/examples/bench.rs` (50 iterations × 4 operations per round: ruled frustum loft, smooth 3-circle loft, `MakePipe` arc+rect solid, `MakePipeShell` 3-circle solid; identical splitmix64 seed `0xB4EF111122334455`, single thread, best of 5 rounds).

| Implementation | Best (ms) | Checksum | Speedup |
| --- | ---: | ---: | ---: |
| OCCT 8.0.2 C++ (`-O2 -ffp-contract=off -fno-fast-math`) | 183.538 | `8342.090429285754` | 1.00× |
| `occt-rs` (`--release`) | 149.214 | `8342.090429285754` | **1.23×** |
