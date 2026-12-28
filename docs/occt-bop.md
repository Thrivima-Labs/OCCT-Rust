# occt-bop

Port of OCCT 8.0.2 `ModelingAlgorithms/TKBO/{BOPAlgo, BRepAlgoAPI}` full Boolean pipeline and `BRepTools_History` maps (Milestone 5c, card T7c). Licensed under **LGPL-2.1-only WITH OCCT-exception-1.0**. Across **52 differential cases** (`goldens/bop_bool.json`, covering Fuse, Cut, Common, Section, Splitter, General Fuse, CellsBuilder, overlapping/partial/coincident boxes, cylinder-through-box, cylinder-boss-box, sphere-cone, box-sphere, rotated cylinder cutting box, disjoint shapes, 3-box multi-argument ops, and error cases):

- **Error / status agreement:** **52 / 52** exact
- **Topology counts (solids/shells/faces/edges/vertices):** **52 / 52** exact
- **History maps (`Generated` / `Modified` / `IsDeleted` across V/E/F/S):** **52 / 52** exact
- **`BRepCheck_Analyzer` validity:** **52 / 52** exact
- **Volume / surface-area / length agreement:** max volume abs error **2.274e-13 (4 ULPs)**, max area abs error **2.274e-13 (1 ULP)**, max length abs error **0.000e0 (0 ULPs)**
- **`occt-shapediff` (22 exported `.brep` cases):** **22 / 22** have **`max_face_dist = 0.000e0`** (9 `Identical`, 6 `Equivalent`, 7 `Different` strictly due to 1e-7 vertex/edge tolerance differences from upstream `occt-bopds`)
- **`cargo clippy -p occt-bop --all-targets -- -D warnings`:** clean (0 warnings, 0 errors)
- **Benchmarks:** **1.28×–1.40× faster** than OCCT 8.0.2 across all 6 workloads with identical checksums

## Design notes

- **Deterministic on any number of threads:** Splitting the faces, sorting faces into solids (`classify_faces`), and building the solids run in parallel by default (`Options::get_parallel_mode()`; OCCT's default is off) and the results are used in their order, so the output is bit-identical to `SetRunParallel(false)` (`tests/parallel.rs`). The oracles, golden tests, and benchmarks execute with `SetRunParallel(false)`. Insertion-ordered `IndexedSet` / `IndexedDataMap` mirror OCCT's `NCollection_IndexedMap` / `NCollection_IndexedDataMap` so shape traversal order is deterministic.
- **Persistent history maps:** `src/history.rs` ports `BRepTools_History` (`Generated`, `Modified`, `IsRemoved`/`IsDeleted`, `Merge`, `ReplaceGenerated`, `ReplaceModified`, `Remove`), exposed on `Builder`, `Bop`, `Section`, `Splitter`, `CellsBuilder`, and all `BRepAlgoAPI_*` wrappers.
- **Upstream reuse:** Reuses `occt-{bopds, inttools, classify, extrema2, brepbuilder, brepbuilder2, check, gprop, bnd, topo, geom, gp, math, int2d, brepadaptor, shapediff}` without duplicating geometry, intersection, or classification logic.
- **Two clean local workarounds for upstream `occt-bopds` bugs (without editing `crates/occt-bopds/`):**
  1. `LocalShapeSet` (`src/shape_ext.rs`): `occt-bopds`'s `ShapeSet` hashes subshapes *with* orientation (`hash_same_oriented`), whereas OCCT `BOPTools_Set.cxx:176` uses `TopTools_ShapeMapHasher` (ignoring orientation). Adjacent/coincident faces sharing oppositely oriented edges fell into different hash buckets in `fill_same_domain_faces` and `BOPAlgo_BOP::build_rc`.
  2. Degenerated-edge filter in `Builder::fill_images_edges` (`src/bopalgo/builder.rs`): `occt-bopds` can leave `has_reference() == true` with an empty `pave_blocks` list on unsplit degenerated pole edges of spheres (OCCT `ProcessDE` clears `myReference = -1` so the original degenerated edge is retained). Skipping empty image lists for degenerated edges prevents `BuilderFace::perform_shapes_to_avoid` from dropping adjacent split seam edges and spherical caps.
- **The same job is done once:** `Cut::new`, `Fuse::new`, `Common::new` and `SectionApi::new` with `perform_now` build at once, as in OCCT. A `build()` after them does nothing as long as nobody has changed the arguments, the result (`Shape::changed_since`), an option or the global precision; after such a change it builds again (`tests/build_again.rs`). OCCT's `Build()` does all the work a second time in any case, and on arguments whose tolerances the first time may have raised. So a result can differ from the one that OCCT gives after a constructor and `Build()`; it is the one that OCCT's constructor gives.
- **Solids that graze each other (not in OCCT):** `src/bopalgo/grazing.rs` takes two flat-faced solids whose faces lie at a tiny angle to each other before the pave filler sees them, and works out the topology from signs (`BRepAlgoAPI_BooleanOperation` with one argument, one tool, no fuzzy value, no gluing). See the departure in `STATUS.md`; tests against closed forms in `tests/grazing.rs`.
- **Wire closed flag:** `WireSplitter::make_wire` calls `w.as_shape().set_closed(brep_tool::is_closed(w.as_shape()))` matching `BOPAlgo_WireSplitter.lxx`.

## Ported files

| OCCT 8.0.2 source | Rust module |
| --- | --- |
| `BRepTools_History.{hxx,cxx}` | `src/history.rs` |
| `BOPAlgo_Operation.hxx` | `src/bopalgo/operation.rs` |
| `BRepFeat_Builder.{hxx,cxx}` (TKFeat, lives here because it is a BOPAlgo_BOP subclass) | `src/bopalgo/feat_builder.rs` (`FeatBuilder`), with two hooks in `builder.rs` (`feat_mode`, `feat_removed`: its Prepare and FillIn3DParts overrides) |
| `BOPAlgo_BuilderShape.{hxx,cxx}` | `src/bopalgo/builder_shape.rs` |
| `BOPAlgo_BuilderArea.hxx` | `src/bopalgo/builder_area.rs` |
| `BOPAlgo_WireEdgeSet.{hxx,lxx}` | `src/bopalgo/wire_edge_set.rs` |
| `BOPAlgo_WireSplitter.{hxx,lxx,cxx}`, `_1.cxx` | `src/bopalgo/wire_splitter.rs` |
| `BOPAlgo_ShellSplitter.{hxx,cxx}` | `src/bopalgo/shell_splitter.rs` |
| `BOPAlgo_BuilderFace.{hxx,cxx}` | `src/bopalgo/builder_face.rs` |
| `BOPAlgo_BuilderSolid.{hxx,cxx}` | `src/bopalgo/builder_solid.rs` |
| `BOPAlgo_Builder.{hxx,cxx}`, `_1.._4.cxx` | `src/bopalgo/builder.rs` |
| `BOPAlgo_BOP.{hxx,cxx}` | `src/bopalgo/bop.rs` |
| `BOPAlgo_Section.{hxx,cxx}` | `src/bopalgo/section.rs` |
| `BOPAlgo_Splitter.{hxx,cxx}` | `src/bopalgo/splitter.rs` |
| `BOPAlgo_CellsBuilder.{hxx,cxx}` | `src/bopalgo/cells_builder.rs` |
| `BOPAlgo_ToolsProvider.{hxx,cxx}` | `src/bopalgo/tools_provider.rs` |
| `BOPAlgo_Tools.cxx`, `BOPTools_AlgoTools*.cxx`, `BOPTools_AlgoTools3D.cxx` (Builder/BOP helpers) | `src/tools.rs` |
| `BRepAlgoAPI_Algo.{hxx,cxx}` | `src/brepalgoapi/algo.rs` |
| `BRepAlgoAPI_BuilderAlgo.{hxx,cxx}` | `src/brepalgoapi/builder_algo.rs` |
| `BRepAlgoAPI_BooleanOperation.{hxx,cxx}` | `src/brepalgoapi/boolean_op.rs` |
| `BRepAlgoAPI_Fuse.{hxx,cxx}` | `src/brepalgoapi/fuse.rs` |
| `BRepAlgoAPI_Cut.{hxx,cxx}` | `src/brepalgoapi/cut.rs` |
| `BRepAlgoAPI_Common.{hxx,cxx}` | `src/brepalgoapi/common.rs` |
| `BRepAlgoAPI_Section.{hxx,cxx}` | `src/brepalgoapi/section.rs` |
| `BRepAlgoAPI_Splitter.{hxx,cxx}` | `src/brepalgoapi/splitter.rs` |
| Internal helpers (`ShapeExt`, `ShapeKey`, `OrientedShapeKey`, `IndexedSet`, `IndexedDataMap`, `LocalShapeSet`) | `src/shape_ext.rs` |
| Error/alert reporting (`BopAlert`, `BopAlertKind`, `BopReport`) | `src/error.rs` |

## How bit-identity is kept

- Plain IEEE-754 operations without `mul_add`; oracle compiled with `-ffp-contract=off -fno-fast-math`, `BOPAlgo_Options::SetRunParallel(false)`, and `%.17g` round-trip JSON output.
- Phase execution order, orientation reversal checks, minimal-angle wire loop tracing, shell splitting, solid classification, and history population mirror OCCT 8.0.2 directly.

## Exceptions and the release build

Fallible geometry/topology calls return `Result` (`src/error.rs`). Algorithm-level errors and warnings are recorded in `BopReport` (`TooFewArguments`, `NullInputShapes`, `BopNotAllowed`, `IntersectionFailed`, `FaceBuilderUnusedEdges`, `UnableToMakeClosedEdgeOnFace`, `RemovalOfIBForEdgesFailed`, `RemovalOfIBForFacesFailed`, etc.) matching OCCT's `Message_Report` without panicking.

## Faithful quirks

- **`BOPAlgo_BOP.cxx:1140`:** Loop `for (i = 1; i < aNb; ++i)` skips the last entry in `aMFS` (preserved in `src/bopalgo/bop.rs`).
- **`BOPAlgo_CellsBuilder::PerformInternal1`:** `SetToFillHistory(isHistory)` is restored *after* `RemoveAllFromResult()`. When `AddToResult(..., material=1, update=true)` produces a single-solid common whose internal-boundary removal returns `false`, `PrepareHistory` is skipped, yielding `(0,0,0)` history for `box_box_cells_common`.
- **`BOPAlgo_Builder_1.cxx:93-94`:** Non-degenerate small edges with no pave blocks intentionally receive an empty image list so they are omitted from the result; unsplit *degenerated* edges are preserved.

## Different from OCCT

- Two solids with flat faces that lie a hair apart (turned or moved against each other by about a millionth) are
  combined without tolerances: points are named by their three planes and every question about them is answered exactly
  (`src/flat_solids`, `tests/flat_solids.rs`). OCCT loses faces or a whole solid there. It is only used for solids whose
  corners all have three planes, with no fuzzy value and no gluing; everything else goes the usual way.

## OCCT undefined behaviour excluded from the goldens

ASan (`-fsanitize=address -g -O1 -ffp-contract=off -fno-fast-math`, `ASAN_OPTIONS=detect_leaks=0`) ran cleanly on `oracle/bop_bool.cpp` with zero memory or UB findings.

## Private helpers & upstream follow-ups

- `src/shape_ext.rs`: `ShapeExt`, `ShapeKey`, `OrientedShapeKey`, `IndexedSet`, `IndexedDataMap`, and `LocalShapeSet`.
- **Upstream `occt-bopds` follow-up 1:** Fix `crates/occt-bopds/src/boptools/set.rs:106` to hash subshapes ignoring orientation (`hash_same` instead of `hash_same_oriented`), matching `BOPTools_Set.cxx:176`.
- **Upstream `occt-bopds` follow-up 2:** Ensure `PaveFiller::process_de` (`crates/occt-bopds/src/bopalgo/pave_filler_8.rs`) clears `myReference = -1` on unsplit degenerated edges even when `pave_blocks` is already empty (and verify `has_flag_out`).
- **Upstream `occt-bopds` tolerance follow-up:** Vertex/edge tolerances on `cyl_through_box_*`, `box_sphere_*`, and `rot_cyl_box_cut` differ by up to `1.0e-7` (e.g. `1.0e-7` vs `2.00001e-7`) despite `0.000e0` Hausdorff distance and isomorphic topology.

## Tests and agreement

Run with `cargo test --release -p occt-bop -- --nocapture` (2 test targets: `bop_bool_differential` covering all 52 golden cases and `brepalgoapi_wrappers_agree` verifying `Fuse`, `Cut`, `Common`, `SectionApi`, `SplitterApi`, `BuilderAlgo`, and `History::merge`).

| Metric | Result |
| --- | --- |
| Golden cases (`goldens/bop_bool.json`) | 52 |
| Error status exact | 52 / 52 (100%) |
| Topology counts (S/Sh/F/E/V) exact | 52 / 52 (100%) |
| History maps (V/E/F/S × M/G/D) exact | 52 / 52 (100%) |
| `occt-check` validity exact | 52 / 52 |
| Max volume abs error / ULPs | `2.274e-13` / 4 ULPs |
| Max surface-area abs error / ULPs | `2.274e-13` / 1 ULP |
| Max edge-length abs error / ULPs | `0.000e0` / 0 ULPs |
| `occt-shapediff` (22 `.brep` cases) | 9 `Identical`, 6 `Equivalent`, 7 `Different` (tolerance-only, `max_face_dist = 0.000e0` on all 22) |

### History-map verification (representative cases)

Format: `Modified / Generated / IsDeleted` counts summed across unique input subshapes of each type (`V`, `E`, `F`, `S`). All 52 cases match OCCT 8.0.2 exactly.

| Case | Result S/Sh/F/E/V | V (M/G/D) | E (M/G/D) | F (M/G/D) | S (M/G/D) |
| --- | --- | --- | --- | --- | --- |
| `box_overlap_fuse` | 1/1/12/30/20 | 0/0/2 | 6/6/0 | 6/18/0 | 0/0/2 |
| `box_overlap_cut` | 1/1/9/21/14 | 0/0/8 | 6/6/9 | 6/18/3 | 1/0/1 |
| `box_overlap_common` | 1/1/6/12/8 | 0/0/14 | 6/6/18 | 6/18/6 | 2/0/0 |
| `box_overlap_section` | 0/0/0/6/6 | 0/0/16 | 0/6/24 | 0/18/12 | 0/0/2 |
| `box_overlap_splitter` | 2/2/12/24/15 | 0/0/7 | 9/6/9 | 9/18/3 | 3/0/0 |
| `box_coincident_fuse` | 1/1/10/20/12 | 8/0/0 | 16/0/0 | 8/0/2 | 0/0/2 |
| `box_coincident_cut` | 1/1/6/12/8 | 8/0/4 | 12/0/8 | 6/0/5 | 1/0/1 |
| `cyl_through_box_cut` | 1/1/7/15/10 | 0/0/2 | 1/2/2 | 3/6/2 | 1/0/1 |
| `cyl_boss_box_fuse` | 1/1/8/15/10 | 0/0/0 | 1/0/0 | 1/0/1 | 0/0/2 |
| `sphere_cone_common` | 1/1/3/7/4 | 0/0/2 | 3/4/2 | 3/4/2 | 2/0/0 |
| `sphere_cone_splitter` | 2/2/4/8/4 | 0/0/2 | 4/4/2 | 4/4/2 | 3/0/0 |
| `box_sphere_fuse` | 1/1/13/24/17 | 0/0/0 | 3/4/0 | 13/18/0 | 0/0/2 |
| `rot_cyl_box_cut` | 1/1/7/21/14 | 0/0/2 | 5/6/2 | 5/18/2 | 1/0/1 |
| `disjoint_fuse` | 2/2/12/24/16 | 0/0/0 | 0/0/0 | 0/0/0 | 0/0/0 |
| `disjoint_common` | 0/0/0/0/0 | 0/0/16 | 0/0/24 | 0/0/12 | 0/0/2 |
| `three_boxes_fuse` | 1/1/18/36/20 | 8/0/0 | 40/0/0 | 24/0/4 | 0/0/3 |
| `three_boxes_cut` | 1/1/6/12/8 | 0/0/16 | 8/0/24 | 4/0/12 | 1/0/2 |
| `box_box_gf` | 3/3/18/36/22 | 0/0/0 | 12/6/0 | 12/18/0 | 4/0/0 |
| `box_box_cells_common` | 1/1/6/12/8 | 0/0/0 | 0/0/0 | 0/0/0 | 0/0/0 |
| `box_box_cells_cut` | 1/1/9/21/14 | 0/0/8 | 6/6/9 | 6/18/3 | 1/0/1 |

## Benchmarks

Pair: `oracle/bop_bench.cpp` (`-O2 -ffp-contract=off -fno-fast-math`) vs `crates/occt-bop/examples/bench.rs` (`--release`), single thread (`SetRunParallel(false)`):

| Benchmark | OCCT 8.0.2 (ns/op) | occt-bop (ns/op) | Ratio (OCCT / Rust) | Checksum |
| --- | ---: | ---: | ---: | --- |
| `box_box_fuse` | 2,317,658.0 | 1,805,999.1 | **1.28× faster** | `3.750000e4` (match) |
| `box_box_cut` | 2,124,338.1 | 1,618,511.3 | **1.31× faster** | `1.750000e4` (match) |
| `box_box_common` | 2,062,118.4 | 1,574,735.5 | **1.31× faster** | `2.500000e3` (match) |
| `cyl_box_cut` | 1,455,418.9 | 1,053,888.1 | **1.38× faster** | `1.607301e4` (match) |
| `cyl_box_fuse` | 1,642,266.4 | 1,210,900.4 | **1.36× faster** | `2.157080e4` (match) |
| `cyl_box_common` | 1,365,273.4 | 977,559.4 | **1.40× faster** | `3.926991e3` (match) |

## Not ported

- `ShapeUpgrade_UnifySameDomain` (not yet ported in workspace): `CellsBuilder::remove_internal_boundaries` fully removes internal boundaries between solids via `BuilderSolid`, while edge/face internal-boundary unification emits `RemovalOfIBForEdgesFailed` / `RemovalOfIBForFacesFailed` warnings and preserves un-unified shapes.
- `BRepAlgoAPI_BuilderAlgo::SimplifyResult` (same dependency on `ShapeUpgrade_UnifySameDomain`).
- `BOPAlgo_Options::SetRunParallel(true)` for the steps inside one `BuilderSolid` other than sorting its internal faces, and for the same-domain faces; they stay sequential.
- `BOPAlgo_PaveFiller::report()` access from `brepalgoapi/*.rs` (`PaveFiller::options` is `pub(crate)` in `occt-bopds`); errors are surfaced as `BopAlertKind::IntersectionFailed`.
