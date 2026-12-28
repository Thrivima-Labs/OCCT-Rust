# occt-bopds

Port of OCCT 8.0.2 `ModelingAlgorithms/TKBO/{BOPDS, BOPTools}` plus the `BOPAlgo` foundation for intersection/paving (`BOPAlgo_Options`, `BOPAlgo_Algo`, `BOPAlgo_PaveFiller` + `_1`..`_11`, and the `BOPAlgo_Tools` helpers used by PaveFiller; Milestone 5b, card T7b). Licensed under **LGPL-2.1-only WITH OCCT-exception-1.0**. Across 22 differential cases (`bopds_core.json`: 8 cases, `bopds_filler.json`: 14 cases, covering box-box overlap & partial, cylinder-through-box, sphere-cone, coincident/tangent faces, disjoint shapes, 3-argument inputs, fuzzy near-touching shapes, box-sphere, rotated cylinder, far-from-origin boxes, and error cases), **698/698 float values match OCCT 8.0.2 bit-for-bit (0 ULPs)**, all interference/pave-block/common-block/face-info counts and error statuses agree exactly, both oracles are ASan-clean, `cargo clippy -p occt-bopds --all-targets -- -D warnings` is clean, and benchmarks are **1.22×–1.51× faster** than OCCT 8.0.2 on 4 of 5 workloads (0.89× on `IntersectVertices`) with matching checksums.

## Design notes

- **Deterministic handle identity:** `PaveBlockHandle` and `CommonBlockHandle` wrap `Rc<RefCell<...>>` paired with a monotonic thread-local `u64` ID used exclusively for `Eq`/`Ord`/`Hash`. This mirrors OCCT's `Handle(BOPDS_PaveBlock)` pointer identity without heap-address nondeterminism. `IndexedPbSet` and `OrderedPbMap` preserve insertion order.
- **Same-shape hashing:** `DS::map_shape_index` keys on `ShapeKey(Shape)` using `Shape::is_same` and `Shape::hash_code` (ignoring orientation), matching `TopTools_ShapeMapHasher`.
- **Parallel intersection:** With `SetRunParallel(true)` (the default here; OCCT's default is off), edge/edge, edge/face, and face/face pairs are intersected at the same time through `occt_parallel::map_mut`, one `Context` per thread. The results enter the data structure in pair order on the calling thread, because pave blocks are `Rc`, so the output is bit-identical to sequential mode. The boxes of the edges and faces, the shrunk ranges of the new pave blocks and the 2D curves of the section edges are worked out in the same way; an edge gets its curves in turn, because each may raise the tolerance that the next one is made with. The other steps are sequential.
- **BVH pair ordering:** `BoxPairSelector::select_pairs` with `same == true` emits ordered pairs `(min(id1, id2), max(id1, id2))` and skips self-pairs, matching `BOPDS_Iterator::Intersect`'s sorted-range loop invariant.
- **Upstream reuse:** Reuses `occt-{gp, math, bspl, geom, topo, bnd, gprop, brepadaptor, extrema, extrema2, int2d, intana, intss, geomint, classify, approx, approx2, projapprox, brepbuilder, brepbuilder2, inttools}` without duplicating geometry, intersection, or classification logic.
- **Internal shape helper:** `src/shape_ext.rs` defines a private `ShapeExt` trait bridging `occt_topo::Shape` to typed downcasts (`as_vertex`, `as_edge`, `as_face`, `as_shell`, `as_solid`), `children`, `tshape_id`, and `hash_same`.

## Ported files

| OCCT 8.0.2 source | Rust module |
| --- | --- |
| `BOPDS_CommonBlock.{hxx,cxx}` | `src/bopds/common_block.rs` |
| `BOPDS_CoupleOfPaveBlocks.hxx` | `src/bopds/couple_of_pave_blocks.rs` |
| `BOPDS_Curve.{hxx,lxx}` | `src/bopds/curve.rs` |
| `BOPDS_DS.{hxx,lxx,cxx}` | `src/bopds/ds.rs` |
| `BOPDS_FaceInfo.{hxx,lxx}` | `src/bopds/face_info.rs` |
| `BOPDS_IndexRange.{hxx,lxx,cxx}` | `src/bopds/index_range.rs` |
| `BOPDS_Interf.hxx` (VV/VE/EE/VF/EF/FF/VZ/EZ/FZ/ZZ) | `src/bopds/interf.rs` |
| `BOPDS_Iterator.{hxx,cxx}` | `src/bopds/iterator.rs` |
| `BOPDS_IteratorSI.{hxx,cxx}` | `src/bopds/iterator_si.rs` |
| `BOPDS_Pair.hxx` | `src/bopds/pair.rs` |
| `BOPDS_Pave.{hxx,lxx}` | `src/bopds/pave.rs` |
| `BOPDS_PaveBlock.{hxx,cxx}` | `src/bopds/pave_block.rs` |
| `BOPDS_Point.hxx` | `src/bopds/point.rs` |
| `BOPDS_ShapeInfo.{hxx,lxx}` | `src/bopds/shape_info.rs` |
| `BOPDS_SubIterator.{hxx,cxx}` | `src/bopds/sub_iterator.rs` |
| `BOPDS_Tools.{hxx,lxx}` | `src/bopds/tools.rs` |
| `BOPTools_AlgoTools.{hxx,cxx}`, `_1.cxx`, `_2.cxx` (PaveFiller subset) | `src/boptools/algo_tools.rs` |
| `BOPTools_AlgoTools2D.{hxx,cxx}`, `_1.cxx` | `src/boptools/algo_tools_2d.rs` |
| `BOPTools_AlgoTools3D.{hxx,cxx}` | `src/boptools/algo_tools_3d.rs` |
| `BOPTools_BoxTree.hxx`, `BoxSelector.hxx`, `PairSelector.hxx` | `src/boptools/box_tree.rs` |
| `BOPTools_ConnexityBlock.hxx` | `src/boptools/connexity_block.rs` |
| `BOPTools_CoupleOfShape.hxx` | `src/boptools/couple_of_shape.rs` |
| `BOPTools_Parallel.hxx` (sequential) | `src/boptools/parallel.rs` |
| `BOPTools_Set.{hxx,cxx}` | `src/boptools/set.rs` |
| `BOPAlgo_Options.{hxx,cxx}` | `src/bopalgo/options.rs` |
| `BOPAlgo_Algo.{hxx,cxx}` | `src/bopalgo/algo.rs` |
| `BOPAlgo_Tools.{hxx,cxx}` (`ComputeToleranceOfCB`, `FillMap`, `IntersectVertices`, `MakeBlocks`, `PerformCommonBlocks`, `TrsfToPoint`) | `src/bopalgo/tools.rs` |
| `BOPAlgo_PaveFiller.{hxx,cxx}` | `src/bopalgo/pave_filler.rs` |
| `BOPAlgo_PaveFiller_{1..11}.cxx` | `src/bopalgo/pave_filler_{1..11}.rs` |

## How bit-identity is kept

- No `mul_add`; plain IEEE-754 operations in OCCT's exact sequence.
- Oracles compiled with `-ffp-contract=off -fno-fast-math`, `BOPAlgo_Options::SetRunParallel(false)`, and `%.17g` round-trip JSON output parsed with `serde_json` `float_roundtrip`.
- All phase execution order, tolerance formulas, `BOPTools_AlgoTools2D::IntermediatePoint` (`PAR_T = 0.43213918`), `BOPTools_AlgoTools::DTolerance()` (`1e-12`), and BVH pair ordering follow OCCT 8.0.2 directly.

## Exceptions and the release build

Fallible upstream geometry/topology calls return `Result` (`src/error.rs`); PaveFiller records `AlertKind` errors/warnings in `Report` (`UserBreak`, `TooFewArguments`, `NullInputShapes`, `IntersectionFailed`, `IntersectionOfPairOfShapesFailed`, `BuildingPCurveFailed`, `TooSmallEdge`, `NotSplittableEdge`, `BadPositioning`, `PostTreatFF`, `SelfInterferingShape`, `AcquiredSelfIntersection`) without panicking.

## Faithful quirks

- `BOPTools_AlgoTools3D.cxx:431`: `GetNormalToSurface` calls `IntTools_Tools::IsDirsCoinside(aDD1U, aDD1U)` instead of `(aDD1U, aDD1V)`. Verified against OCCT 8.0.2 oracle (`get_normal_pln: true`, `get_normal_cyl: true`).
- `BOPDS_FaceInfo::Clear()` clears `In` and `On` sets while leaving `Sc` intact.
- `BOPDS_Pair::operator<` compares ordered `(index1, index2)` while `operator==`/hash are unordered.
- `BOPDS_Pave`: `IsLess` compares parameter only; `IsEqual`/hash compare both index and parameter.
- `BOPDS_DS::ComputeParameter` only checks curve start/end parameters and falls back to `0.0`.
- `BOPDS_DS::prepareFaces` stores the containing face index in a degenerated edge's `Flag`.
- `BOPDS_DS::prepareSolids` only runs when `myArguments.Length() == 1`; consequently `ShapeInfo(0).Box()` is void for multi-argument inputs (and OCCT's `BOPDS_IteratorSI::Intersect` throws `Bnd_Box is void` if invoked on a multi-argument `BOPDS_DS`).
- `BOPDS_PaveBlock::Update(lpb, true)` clears `myExtPaves` so `ContainsParameter(0.5, 1e-7)` returns `false` on the parent block afterward.
- `BOPTools_AlgoTools::DTolerance()` returns `1.0e-12`; `BOPTools_AlgoTools2D::IntermediatePoint` uses `PAR_T = 0.43213918`.

## Section curves on existing edges

`BOPAlgo_PaveFiller::IsExistingPaveBlock` (the BVH-tree overload of `_6.cxx`, used by `MakeBlocks` for each section
pave block) is ported whole: the candidate ON/IN pave blocks come from the box of the first point; the last point
counts on a candidate when it shares the vertex (2) or lies in its box (1); a common block gets the larger of the
vertex tolerances, doubled when it is a common block with a face; an edge sharing both vertices but not a common
block gets twice `min(0.001, 10 * TolCheck, ...)` when the projected middle point runs along the curve
(`|cos| >= 0.9063`), and its distance counts twice; the middle point, then each end not on a shared vertex, must
project within that tolerance (`ComputePE`), and the closest candidate wins. An earlier shortcut only accepted a
block with the same two vertices whose middle was within the edge tolerance; on coaxial revolved pieces sharing a
surface of revolution it matched section curves to unrelated edges and a Common came out at -2654 where OCCT gives
0.0153 (`occt-bop` `wave2_missions::scale_cone_spun_10x` checks every pair of those pieces against
inclusion-exclusion). With the whole function the pave filler's interferences, curves and section edges on those
pieces are identical to OCCT's, including OCCT's own failure at scale 1 (a tangent corner where section curves end
1e-4 from the shared vertex; the fuse acquires a self-intersection and loses its material in both kernels).

The tolerance such an edge gets is measured at 23 places along it; OCCT measures in the middle only, and an edge given
too small a tolerance is not found on the other face, which then stays uncut.

## OCCT undefined behaviour excluded from the goldens

ASan (`-fsanitize=address -g -O1 -ffp-contract=off -fno-fast-math`, `ASAN_OPTIONS=detect_leaks=0`) ran cleanly on both `oracle/bopds_core.cpp` and `oracle/bopds_filler.cpp` with zero memory or UB findings. Calling `BOPDS_IteratorSI::Prepare` on a 2-argument `BOPDS_DS` triggers `Standard_ConstructionError: Bnd_Box is void` in OCCT 8.0.2 because solid boxes are not computed for multi-argument inputs; `bopds_core` tests `BOPDS_IteratorSI` on a single-solid `DS` as intended.

## Private helpers

- `src/shape_ext.rs`: `ShapeExt` trait (`as_vertex`, `as_edge`, `as_face`, `as_shell`, `as_solid`, `children`, `tshape_id`, `hash_same`, `hash_same_oriented`). Candidates for `occt-topo` if other crates need identical ergonomic helpers.

## Tests and agreement

Run with `cargo test --release -p occt-bopds -- --nocapture`.

| Golden | Cases | Float values compared | Bit-identical (0 ULPs) | Worst ULPs | Structural / error status |
| --- | ---: | ---: | ---: | ---: | --- |
| `goldens/bopds_core.json` | 8 | 18 | 18 (100.00%) | 0 | All bools, counts, pairs, and chains exact |
| `goldens/bopds_filler.json` | 14 | 680 | 680 (100.00%) | 0 | All 14 cases exact (VV/VE/EE/VF/EF/FF, tangent, curves, points, PB, CB, FI, split edges, errors) |
| **Total** | **22** | **698** | **698 (100.00%)** | **0** | **22/22 cases exact** |

## Benchmarks

Pair: `oracle/bopds_bench.cpp` (`-O2 -ffp-contract=off -fno-fast-math`) vs `crates/occt-bopds/examples/bench.rs` (`--release`), single thread (`SetRunParallel(false)`), identical splitmix64 seed `0xB09D5B37C400001`, best of 5 runs:

| Benchmark | OCCT 8.0.2 (ns/op) | occt-bopds (ns/op) | Ratio (OCCT / Rust) | Checksum |
| --- | ---: | ---: | ---: | --- |
| `DS::Init+Iter::Prepare` | 61,291.2 | 45,238.0 | 1.35× faster | `1.48e+04` (match) |
| `PaveFiller::box_box` | 959,742.9 | 636,020.2 | 1.51× faster | `5.20e+03` (match) |
| `PaveFiller::cyl_box` | 443,670.3 | 301,027.1 | 1.47× faster | `2.90e+03` (match) |
| `PaveFiller::disjoint` | 57,353.5 | 47,008.6 | 1.22× faster | `1.36e+04` (match) |
| `Tools::IntersectVertices` | 24,361.6 | 27,314.8 | 0.89× | `2.00e+02` (match) |

## Not ported & gaps / follow-ups

- **Out of scope (next wave `occt-bop`):** `BOPAlgo_Builder`, `BOPAlgo_BOP`, `BOPAlgo_Section`, `BOPAlgo_Splitter`, `BOPAlgo_CellsBuilder`, `BRepAlgoAPI_*`, and the remaining `BOPAlgo_Tools` / `BOPTools_AlgoTools` methods only used by Builder/BOP.
- **Deferred `PaveFiller` edge-case branches (not triggered by current analytic goldens):**
  - `BOPAlgo_PaveFiller_6.cxx` full `PostTreatFF` (lines 1180–1687), `ProcessExistingPaveBlocks`, `UpdateExistingPaveBlocks`, `CorrectToleranceOfSE`, `PutSEInOtherFaces`, and seam-edge face-shifting in `PerformFF` (lines 404–486).
  - `BOPAlgo_PaveFiller::fill_pi_steps` progress-indicator stub.
  - `BOPDS_Iterator` / `IteratorSI` accept `check_obb` but do not yet filter by `Bnd_OBB` (`occt-bnd`/`occt-inttools` lack `Bnd_OBB`).
  - `pave_filler_8.rs::fill_paves_de` `Geom2dAPI_ProjectPointOnCurve` fallback branch (`_8.cxx:315-329`).
  - `pave_filler_3.rs`/`5.rs`/`6.rs` discard `trsf_to_point` rather than transforming far-from-origin shapes (note `far_from_origin` box-box already matches at 0 ULPs; curved far-from-origin shapes may want this wired in a follow-up).
  - `pave_filler_6.rs` valid-range check uses a chord/midpoint approximation instead of `BRepLib::FindValidRange` (currently private in `occt-inttools/src/helpers.rs`).
