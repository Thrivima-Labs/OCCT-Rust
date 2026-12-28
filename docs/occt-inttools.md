# `occt-inttools` — OCCT 8.0.2 `ModelingAlgorithms/TKBO/IntTools`

Port of Open CASCADE Technology (OCCT) 8.0.2 `ModelingAlgorithms/TKBO/IntTools` (card T7a — Milestone 5a: Booleans intersection foundation).

**Headline:** **579 values compared with OCCT 8.0.2, 579 bit-identical (100.00%), worst 0 ulps**, with **3 error cases agreed** (`ee_err`, `ef_err`, `ff_uninit`) and **1 closed Bezier/Bezier loop** verified geometrically to `< 4.5e-9` (its start and end now OCCT's, from `IntTools_TopolTool`'s sampling; the approximation in between is not yet). `cargo clippy -p occt-inttools --all-targets -- -D warnings` and `cargo test --release -p occt-inttools -- --nocapture` both pass with 0 warnings.

---

## Scope & Design Notes

- Provides the full intersection foundation required for `BOPDS` / `BOPAlgo_PaveFiller` (Wave 5b):
  - Core types (`Range`, `CommonPrt`, `Curve3d`, `PntOnFace`, `PntOn2Faces`, `ShrunkRange`, `MarkedRangeSet`, `Root`, `CurveRangeSample`, `SurfaceRangeSample`, `CurveRangeLocalizeData`, `SurfaceRangeLocalizeData`, plus `int_tools` free functions).
  - Support utilities (`Tools`, `TopolTool`, `FClass2d`, `Context`).
  - Intersectors (`EdgeEdge`, `BeanFaceIntersector`, `EdgeFace`, `WLineTool`, `FaceFace` wrapping `occt-geomint::IntSS`, `LineConstructor`, and `WLApprox`).
- No finished dependency crates were modified. Missing lower-layer helpers are kept private in `src/helpers.rs`, `src/bnd_curve_helper.rs`, `src/face_face.rs`, and `src/fclass2d.rs` and listed below as follow-ups.
- Operations preserve OCCT's exact floating-point evaluation order, tolerances, and branching without `mul_add`.

## Ported Files

| Rust file | OCCT 8.0.2 source | Key types / functions |
|---|---|---|
| `src/lib.rs` | — | Module wiring & re-exports |
| `src/error.rs` | — | `Error`, `Result`, `From` impls |
| `src/range.rs` | `IntTools_Range.{hxx,cxx}` | `Range` |
| `src/common_prt.rs` | `IntTools_CommonPrt.{hxx,cxx}` | `CommonPrt` |
| `src/curve.rs` | `IntTools_Curve.{hxx,cxx}` | `Curve3d` |
| `src/pnt_on_face.rs` | `IntTools_PntOnFace.{hxx,cxx}`, `IntTools_PntOn2Faces.{hxx,cxx}` | `PntOnFace`, `PntOn2Faces` |
| `src/root.rs` | `IntTools_Root.{hxx,cxx}` | `Root` |
| `src/marked_range_set.rs` | `IntTools_MarkedRangeSet.{hxx,cxx}` | `MarkedRangeSet` (1-based indices) |
| `src/range_sample.rs` | `IntTools_{Base,Curve,Surface}RangeSample`, `IntTools_{Curve,Surface}RangeLocalizeData` | `CurveRangeSample`, `SurfaceRangeSample`, `CurveRangeLocalizeData`, `SurfaceRangeLocalizeData` |
| `src/shrunk_range.rs` | `IntTools_ShrunkRange.{hxx,cxx}` | `ShrunkRange` |
| `src/int_tools.rs` | `IntTools.{hxx,cxx}` | `length`, `remove_identical_roots`, `sort_roots`, `find_root_states`, `parameter`, `get_radius`, `prepare_args` |
| `src/topol_tool.rs` | `IntTools_TopolTool.{hxx,cxx}` | `TopolTool<'a>` |
| `src/fclass2d.rs` | `IntTools_FClass2d.{hxx,cxx}` | `FClass2d` |
| `src/tools.rs` | `IntTools_Tools.{hxx,cxx}` | `Tools` |
| `src/context.rs` | `IntTools_Context.{hxx,cxx}` | `Context` |
| `src/edge_edge.rs` | `IntTools_EdgeEdge.{hxx,lxx,cxx}` | `EdgeEdge` |
| `src/bean_face.rs` | `IntTools_BeanFaceIntersector.{hxx,cxx}` | `BeanFaceIntersector` |
| `src/edge_face.rs` | `IntTools_EdgeFace.{hxx,cxx}` | `EdgeFace` |
| `src/wline_tool.rs` | `IntTools_WLineTool.{hxx,cxx}` | `WLineTool` |
| `src/face_face.rs` | `IntTools_FaceFace.{hxx,cxx}` | `FaceFace` |
| `src/helpers.rs` | Private helpers (`gce_MakeCirc`, `BRepLib::FindValidRange`) | `cmin`, `cmax`, `dir_nc`, `gce_make_circ_3p`, `find_valid_range` |
| `src/bnd_curve_helper.rs` | Private helper (`BndLib_Add3dCurve::Add`) | `add_curve_adaptor_range`, `add_curve_adaptor`, `add_geom_curve_range` |

## Faithful OCCT Quirks Preserved

1. `IntTools_CommonPrt` copy constructor resets `myAllNullFlag = false`; `Assign` appends `Other.myRanges2` without clearing.
2. `IntTools_EdgeEdge::ComputeLineLine` pushes `CommonPrt` via copy constructor semantics (`cp.clone()`), resetting `myAllNullFlag` to `false` (confirmed by `ee.ll_coinc_qcc`).
3. `IntTools_Curve::D0` uses `||` instead of `&&` when checking `FirstParameter()` / `LastParameter()`.
4. `IntTools::RemoveIdenticalRoots` increments `k` even after `Remove(k)`, skipping the shifted element.
5. `IntTools_Tools::IsVertex(edge, t)` overwrites `aTolV2 = aTolV * aTolV` with `1.e-12`.
6. `IntTools_Tools::RejectLines` unwraps `Geom_TrimmedCurve` in place on input items.
7. `IntTools_WLineTool.cxx:143`: `IsPointInDegeneratedZone` calls `aS1->Bounds(...)` instead of `aS2->Bounds(...)`.
8. `IntTools_WLineTool.cxx:222`: `IsPointInDegeneratedZone` initializes `bFlag = false` and returns `!bFlag` (`true`) when no degenerated zone triggers an early return (confirmed by `wline` golden: `deg_yes: true, deg_no: true`).
9. `IntTools_WLineTool.cxx:1050`: dead condition `X < umin && X > umax && Y < vmin && Y > vmax` is always false and omitted.
10. `IntTools_FaceFace.cxx:2536`: `PerformPlanes` calls `aCurve.SetFirstCurve2d(H1)` instead of `SetSecondCurve2d(H1)` when `!theApprox2` (confirmed by `pln_pln_cross_no2`: `has1: false, has2: false`).

## Different from OCCT

- `BeanFaceIntersector`: the box of a piece of a B-spline face is let out by the bound its poles give for how far it bends
  between the points of the grid (`int_cs::PatchBulge` in occt-extrema2), or by the bend measured on the grid for rational
  and periodic faces, both for the steps within the piece. OCCT has one estimate for the whole face, which depends on how
  the face lies and can be far too small or too large (`tests/askew_spline_faces.rs`; see `STATUS.md`).
- `BeanFaceIntersector` keeps the boxes of a face's parts in the context, without a tolerance, and every edge enlarges
  them by its own. OCCT keeps them enlarged by the tolerance of the first edge that needed them, so what comes out for
  an edge can depend on the edges before it, and in parallel mode on which thread was quicker (`tests/order.rs`: one
  line of 24 differed in 6 of about 90 random sets, mostly by the last bit of a parameter, once by 0.006).
- `FaceFace` sends two faces turning about one axis, one of them a surface of revolution, to `src/coaxial.rs`: the
  section is the parallels through the crossings of their meridians (a plane curve / curve intersection), exact
  circles with iso-line pcurves, where OCCT walks the pair. The walk loses a crossing where the meridians agree to
  high order. Tangent zones of the meridians still go to the walk. See docs/STATUS.md, "Deliberate departures".
- `FaceFace` always refines a section's pcurve near a sphere's pole, until the longitude turns by no more than 0.35 per
  stretch. A curve that passes a pole within a hundredth of the radius turns almost half round over a stretch too short
  to see in space, and the 1e-5 check at a few places let a wrong meridian through
  (`crates/occt-bop/tests/beside_a_pole.rs`).
- An edge whose B-spline, Bezier or offset curve is moved by a location is boxed by the moved curve's own box. A box
  around sampled points could be smaller than the edge, and crossings of edges were lost
  (`crates/occt-bop/tests/moved_spline_walls.rs`).
- `FaceFace` lays a section curve again where it misses its surfaces by more than 5e-7, through points solved on both,
  with a knot where it crosses a knot line of a surface that is only once or twice differentiable
  (`src/exact_section.rs`). One smooth curve fitted through such a section runs past the knot by some 1e-5. Between
  smooth surfaces a section is only laid again where it strays beside a place at which they nearly touch, and then all
  sections of the pair or none, so that they still meet (`crates/occt-bop/tests/sections_across_knots.rs`,
  `pipe_flange.rs`, `tangent_tori.rs`). A section that ends where its surfaces touch gets its direction there from the
  difference of their second fundamental forms.
- `FaceFace` carries a walked section on over the seam of a closed surface where the search found no start for the piece
  behind it, and ends sections where the boundaries of the two faces cross. See docs/STATUS.md, "Deliberate departures".
- `FaceFace` drops a section that ends up on neither surface (by more than 0.01 and a hundredth of its length).
- `BeanFaceIntersector` boxes the parts of a spline surface by its second derivatives. OCCT guesses one margin for all
  parts from a box along the axes, so what it finds changes as the part is turned. Where the search for nearest points
  finds none in a cell, Newton's method is tried from the cell's middle.

## AddressSanitizer Findings

All 3 oracle binaries (`inttools_core`, `inttools_ctx_ef`, `inttools_ff`) were compiled with `-O1 -g -fsanitize=address -fno-omit-frame-pointer` and run with `ASAN_OPTIONS=detect_leaks=0`:

- **Excluded OCCT 8.0.2 UB:** Calling `IntTools_EdgeFace::Perform()` on a default-constructed `IntTools_EdgeFace` (unset edge) causes a null-pointer dereference (`SEGV on address 0x48`) inside `BRep_TEdge::Degenerated()` called from `IntTools_EdgeFace::CheckData()`. Excluded from `oracle/inttools_ctx_ef.cpp` and replaced with a degenerated-edge error case (`ef_err`, `ErrorStatus() == 3`).
- After that exclusion, all 3 oracles passed ASan cleanly with zero errors.

## Differential Verification

| Test / Golden | Cases | Values compared | Bit-identical | Worst ULPs | Error cases agreed | Notes |
|---|---:|---:|---:|---:|---:|---|
| `tests/core.rs` (`goldens/inttools_core.json`) | 21 | 91 | 91 (100.00%) | 0 | 0 | `MarkedRangeSet`, `Curve/SurfaceRangeSample`, `IntTools` statics (incl. `RemoveIdenticalRoots` quirk), `ShrunkRange`, `Tools`, `TopolTool`, `FClass2d` |
| `tests/ctx_ef.rs` (`goldens/inttools_ctx_ef.json`) | 35 | 144 | 144 (100.00%) | 0 | 2 | `Context` (V/E, V/F, 2D/3D classification, UV/BndBox), `EdgeEdge`, `BeanFaceIntersector`, `EdgeFace` (primitives, cylinders, cones, spheres, B-splines, Bezier, tangent, fuzzy, `ee_err`, `ef_err`) |
| `tests/ff.rs` (`goldens/inttools_ff.json`) | 25 | 344 | 344 (100.00%) | 0 | 1 | `FaceFace` (planes, quadrics, torus, plane/B-spline, B-spline/B-spline, fuzzy, `PrepareLines3D`, `ff_uninit`), `WLineTool`. Closed `bez_bez` loop also checks `f`, `l`, `ttol` at 0 ULPs and verifies surface residual `< 4.5e-9` (Rust) vs `3.5e-8` (OCCT). |
| **Total** | **81** | **579** | **579 (100.00%)** | **0** | **3** | |

## Benchmarks

Single-threaded, best of 5 runs, same splitmix64 seed (`0xB001EA471100001`) and inputs (`oracle/inttools_bench.cpp` vs `crates/occt-inttools/examples/bench.rs`):

| Benchmark | OCCT 8.0.2 (ns/op) | Rust (ns/op) | Ratio (Rust / OCCT) | Checksum (both) |
|---|---:|---:|---:|---|
| `Tools::SegPln` | 15.8 | 23.3 | 1.47x | `1.078771761242e+05` |
| `EdgeEdge::LineLine` | 370.7 | 646.4 | 1.74x | `1.534213647859e+04` |
| `EdgeFace::LinePlane` | 76,295.3 | 64,575.0 | **0.85x** (1.18x faster) | `4.000000000000e+03` |
| `FaceFace::PlanePlane` | 624.0 | 596.5 | **0.96x** (1.05x faster) | `1.000022244949e+04` |
| `FaceFace::PlaneCyl` | 274,790.3 | 238,732.5 | **0.87x** (1.15x faster) | `2.513274122872e+03` |

All 5 benchmark checksums match to every printed digit.

## Not Ported & Follow-Ups

1. **`IntTools_TopolTool` sampling (done):** `occt-intss`'s `TopolTool::new_int_tools` carries IntTools_TopolTool's `ComputeSamplePoints` / `NbSamplesU/V` / `SamplePoint` / `SamplePnts` overrides (`adaptor/int_tools_sampling.rs`), and `FaceFace` gives IntPatch those tools, as IntTools_FaceFace does. A torus is sampled 50 x 10 (deflection 1e-2) instead of 15 x 15, which changes IntPolyh's start points: on a bull-nose groove the walk had missed one of OCCT's four section lines (tests/ff_start_points.rs; occt-bop tangent_tori_full_groove_off_the_seams). The closed `bez_bez` loop now starts and ends at OCCT's point; its tolerance and middle point still differ (approximation).
2. **Private helpers to upstream to lower crates:**
   - `src/helpers.rs`: `gce_make_circ_3p` (`gce_MakeCirc`), `find_valid_range` (`BRepLib::FindValidRange`).
   - `src/bnd_curve_helper.rs`: `BndLib_Add3dCurve::Add` over `CurveAdaptor`.
   - `src/face_face.rs`: `project_line_on_plane` (`ProjLib_Plane::Project(gp_Lin)`).
   - `src/fclass2d.rs`: `polygon_properties` (`Poly::PolygonProperties`).
3. **`IntTools_Context`:** `Bnd_OBB` and `Geom2dHatch_Hatcher` caches are not yet ported (not needed for V/E, V/F, E/E, E/F, F/F intersections).
4. **Sequential `FaceFace::Perform`:** `theToRunParallel` is not yet wired to parallel execution.
