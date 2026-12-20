# occt-shapefix

Rust port of Open CASCADE Technology (OCCT) 8.0.2 `TKShHealing/ShapeFix` (Milestone 7b). Across 2 deterministic goldens (230 cases, 367 KB total) and 8 integration tests, **1,217 / 1,217 floating-point values are bit-identical (100.00%, worst 0 ulps)**, **15 / 15 topology cases match exactly** (entity counts, orientations, flags, and statuses), `cargo clippy -p occt-shapefix --all-targets -- -D warnings` is clean, all oracles pass AddressSanitizer cleanly, and all 4 paired benchmarks produce bit-identical checksums.

## Design notes

- **Reusing existing workspace crates**: `occt-shapefix` builds on `occt-shapeanalysis`, `occt-sewing`, `occt-brepbuilder`, `occt-brepbuilder2`, `occt-brepadaptor`, `occt-projapprox`, `occt-check`, `occt-classify`, `occt-extrema`, `occt-extrema2`, `occt-int2d`, `occt-geom`, `occt-topo`, `occt-gp`, `occt-math`, `occt-bnd`, `occt-bspl`, `occt-convert`, `occt-gprop`, and `occt-shapediff`. No other crate was modified.
- **No `Clone` on analyzer-backed fixers**: `ShapeAnalysisWire` and `ShapeAnalysisSurface` do not derive `Clone`, so `ShapeFixWire`, `ShapeFixFace`, `ShapeFixShell`, `ShapeFixSolid`, and `ShapeFixShape` also do not derive `Clone`.
- **Private helper subsets for unported upstream packages**:
  - `src/project_curve.rs` implements a private subset of `ShapeConstruct_ProjectCurveOnSurface` (not yet in `occt-shapeanalysis`) using `occt-projapprox` (`geom_proj_lib::project_on_plane`, `ProjectedCurve`), `ShapeAnalysisSurface`, and `Geom2dApiInterpolate`.
  - `src/wire_vertex.rs` includes a private `WireVertexAnalyzer` port of `ShapeAnalysis_WireVertex` (not yet in `occt-shapeanalysis`).
- **Auto-initialized `ReShape` context in `ShapeFixComposeShell::perform`**: OCCT segfaults if `SetContext` was not called before `Perform()`. The Rust port initializes a default `ShapeBuildReShape` context when `None`.
- **Serialized `.brep` round-trip in oracles**: `oracle/shapefix_core.cpp`, `oracle/shapefix_topo.cpp`, and `oracle/shapefix_bench.cpp` round-trip shapes through `BRepTools::Write`/`Read` (VERSION_3) so OCCT and Rust evaluate bit-identical input geometry and tolerances.

## Ported files

| OCCT 8.0.2 source (`TKShHealing/ShapeFix/`) | Rust module (`crates/occt-shapefix/src/`) |
|---|---|
| `ShapeFix.{hxx,cxx}` (`SameParameter`, `EncodeRegularity`, `RemoveSmallEdges`, `FixVertexPosition`, `LeastEdgeSize`) | `shapefix.rs` |
| `ShapeFix_Root.{hxx,lxx,cxx}` | `root.rs` |
| `ShapeFix_ShapeTolerance.{hxx,cxx}` | `shape_tolerance.rs` |
| `ShapeFix_Edge.{hxx,cxx}` | `edge.rs` |
| `ShapeFix_EdgeConnect.{hxx,cxx}` | `edge_connect.rs` |
| `ShapeFix_EdgeProjAux.{hxx,cxx}` | `edge_proj_aux.rs` |
| *(private subset of `ShapeConstruct_ProjectCurveOnSurface`)* | `project_curve.rs` |
| `ShapeFix_WireSegment.{hxx,cxx}` | `wire_segment.rs` |
| `ShapeFix_WireVertex.{hxx,cxx}` (+ private `ShapeAnalysis_WireVertex`) | `wire_vertex.rs` |
| `ShapeFix_SplitTool.{hxx,cxx}` | `split_tool.rs` |
| `ShapeFix_IntersectionTool.{hxx,cxx}` | `intersection_tool.rs` |
| `ShapeFix_Wire.{hxx,lxx,cxx}` | `wire.rs` |
| `ShapeFix_Wireframe.{hxx,lxx,cxx}` | `wireframe.rs` |
| `ShapeFix_FaceConnect.{hxx,cxx}` | `face_connect.rs` |
| `ShapeFix_Face.{hxx,lxx,cxx}` | `face.rs` |
| `ShapeFix_FixSmallFace.{hxx,cxx}` | `fix_small_face.rs` |
| `ShapeFix_Shell.{hxx,lxx,cxx}` | `shell.rs` |
| `ShapeFix_Solid.{hxx,lxx,cxx}` | `solid.rs` |
| `ShapeFix_FixSmallSolid.{hxx,cxx}` | `fix_small_solid.rs` |
| `ShapeFix_Shape.{hxx,lxx,cxx}` | `shape.rs` |
| `ShapeFix_FreeBounds.{hxx,lxx,cxx}` | `free_bounds.rs` |
| `ShapeFix_SplitCommonVertex.{hxx,cxx}` | `split_common_vertex.rs` |
| `ShapeFix_ComposeShell.{hxx,cxx}` | `compose_shell.rs` |
| crate root / errors | `lib.rs`, `error.rs` |

## How bit-identity is kept

- Exact operation order matching OCCT C++ source; no `mul_add` / FMA.
- `ShapeFix_EdgeProjAux::project_cos` delegates to `ShapeAnalysisCurve::project_adaptor` with `AdaptorCurveTool::new(CurveAdaptor::OnSurface(Box::new(cons.clone())))` so projected parameters match OCCT at 0 ULPs (e.g. `last = sqrt(5)` = `2.2360679774997907e0`).
- `ShapeFix_FreeBounds::perform` clones existing `self.wires` before dispatching `newwires` so previously closed wires are preserved.
- Oracles compiled directly against `~/.local/opt/occt-8.0.2` with `-O2 -ffp-contract=off -fno-fast-math`.
- `serde_json` `float_roundtrip` preserves `%.17g` golden values.

## Faithful quirks

Kept verbatim to match OCCT 8.0.2:

- `ShapeFix_ShapeTolerance::limit_tolerance` (`ShapeFix_ShapeTolerance.cxx:118`, `src/shape_tolerance.rs`): for `ShapeEnum::Wire`, the edge `LimitTolerance` return value is not ORed into `fait` (only its vertices are).
- `ShapeAnalysis_WireVertex::SetStart` (`ShapeAnalysis_WireVertex.cxx:208`, `src/wire_vertex.rs:140`): writes `u_fol` instead of `u_pre`.
- `ShapeFix_EdgeProjAux::IsIso` (`src/edge_proj_aux.rs:95`): always returns `false` in OCCT 8.0.2.
- `ShapeFix_FixSmallFace::shape()` (`src/fix_small_face.rs:62`): returns `&self.result` (`myResult`), matching OCCT (`#[allow(clippy::misnamed_getters)]`).

## OCCT undefined behaviour / crashes found in ASan oracle checks

Both golden-generating oracles were built with `-fsanitize=address -g -O1 -ffp-contract=off -fno-fast-math` and run with `ASAN_OPTIONS=detect_leaks=0`:

- `oracle/shapefix_topo.cpp`: clean under ASan after calling `cs_fix.SetContext(new ShapeBuild_ReShape)` before `Perform()`. Without `SetContext`, OCCT 8.0.2 `ShapeFix_ComposeShell::Perform()` dereferences a null `Context()` handle in `LoadWires` (segfault).
- `oracle/shapefix_core.cpp`: clean under ASan after unfreezing edges (`e.Free(true)`) before `ShapeFix_WireVertex::FixSame()` (which otherwise throws `TopoDS_FrozenShape` on shapes read back via `BRepTools::Read`; wrapped in `try/catch(Standard_Failure)` fallback).

No case needed exclusion from the goldens.

## Tests and agreement

Run with `cargo test --release -p occt-shapefix -- --nocapture`: **8 passed, 0 failed** (7 in `tests/core.rs`, 1 in `tests/topo.rs`).

| Golden | Size | Cases | Test | Values compared | Bit-identical | Worst ulps | Discrete / topology |
|---|---:|---:|---|---:|---:|---:|---|
| `goldens/shapefix_core.json` | 329 KB | 215 | `root` (60) | 300 | 300 (100.00%) | 0 | exact |
| | | | `shape_tolerance` (53) | 636 | 636 (100.00%) | 0 | exact |
| | | | `least_edge_size_test` (35) | 35 | 35 (100.00%) | 0 | exact |
| | | | `wire_segment_test` (40) | 200 | 200 (100.00%) | 0 | exact |
| | | | `wire_vertex_test` (3) | 24 | 24 (100.00%) | 0 | exact |
| | | | `edge_connect_test` (20) | 20 | 20 (100.00%) | 0 | exact |
| | | | `edge_ops_and_proj_aux_and_regularity` (4) | 2 | 2 (100.00%) | 0 | `edge_add_c3d`, `edge_box_fix`, `edge_proj_aux`, `encode_regularity` exact |
| `goldens/shapefix_topo.json` | 38 KB | 15 | `shapefix_topo_suite` (15) | — | — | — | 15/15 exact (`wire_reorder`, `face_orient`, `face_natural_bound`, `shell_orient`, `solid_from_shell`, `fix_small_solid` ×3, `shape_fix` ×4, `free_bounds`, `split_common_vertex`, `compose_shell`) |
| **Total** | **367 KB** | **230** | **8 tests** | **1,217** | **1,217 (100.00%)** | **0** | **all discrete & topology checks exact** |

## Benchmarks

Single-threaded, best of 5 runs, `N = 1024`, splitmix64 seed `0x5F1B0001` (`oracle/shapefix_bench.cpp` vs `crates/occt-shapefix/examples/bench.rs`). All checksums are bit-identical between Rust and OCCT.

| Operation | OCCT (ns/op) | Rust (ns/op) | Ratio (Rust/OCCT) | Checksum (equal) |
|---|---:|---:|---:|---|
| `root_limit_tol` | 0.63 | 0.02 | 0.03× | `9.72037132376141422e+00` |
| `least_edge_size` | 996.92 | 1178.10 | 1.18× | `2.04800000000000000e+03` |
| `shape_tol_limit` | 1550.52 | 2153.45 | 1.39× | `0.00000000000000000e+00` |
| `wire_segment_patch` | 38.20 | 2.82 | 0.07× | `1.02400000000000000e+04` |

Note: the very low Rust timings on `root_limit_tol` and `wire_segment_patch` reflect tighter inlining/LLVM optimization compared with cross-DSO virtual calls into `libTKShHealing.so`.

## Not ported, partial stubs, and follow-ups

- **`ShapeConstruct` upstream gap**: `ShapeConstruct_ProjectCurveOnSurface` and `ShapeConstruct::JoinCurves` are not yet in `occt-shapeanalysis`. `src/project_curve.rs` provides a private subset for `ShapeFix_Edge::fix_add_pcurve`. `ShapeFix_Wireframe::merge_small_edges` supports `mode_drop = true` and sets `Status::Fail1` when `mode_drop = false` (full curve joining deferred).
- **`ShapeAnalysis_WireVertex` upstream gap**: ported privately inside `src/wire_vertex.rs`; can be moved to `occt-shapeanalysis` when needed.
- **Partial / stubbed `ShapeFix_Wire` methods**: `fix_self_intersecting_edge` (sets `Status::Fail1` when `check_self_intersecting_edge_pts` reports self-intersection), `fix_notched_edges`, `fix_tails`, and limited `fix_gap2d`.
- **Partial / stubbed `ShapeFix_Face` methods**: `fix_missing_seam` (returns `false` on 2-wire missing seam), `fix_loop_wire`, `fix_wires_two_coinc_edges`, `fix_periodic_degenerated`, and `fix_split_face` (checks `map_wires.len() > 1` only).
- **Partial / stubbed `ShapeFix_FixSmallFace` methods**: `split_one_face`, `fix_pin_face`, `fix_face`, and `fix_shape`.
- **Multi-patch `ShapeFix_ComposeShell`**: single-patch (1×1) `CompositeSurface` grids are implemented and verified; multi-patch grid splitting sets `Status::Fail4` and returns `false`.
- **`Error::NotImplemented`**: variant exists in `src/error.rs` for unimplemented upstream branches as they are expanded.
