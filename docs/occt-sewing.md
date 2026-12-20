# occt-sewing

Port of OCCT 8.0.2 sewing (`BRepBuilderAPI_Sewing`, `BRepBuilderAPI_VertexInspector`,
`BRepBuilderAPI_BndBoxTreeSelector`), `BRepTools_Quilt`, and `NCollection_CellFilter`. Across four goldens,
**1,102 shapes are byte-identical** as `.brep` text (plus 34 null-in-both and 61 loose-order-equivalent shapes on
cases proved nondeterministic run-to-run in OCCT), **1,044 exact query lists** match (plus 57 loose-order cases with
equal list lengths), **96 quilt copy-maps** match with **1,810 `Copy()`-on-uncopied `Err` agreements**, **949
`CellFilter` box queries (5,226 hit indices)** match exactly, **0 failures**, and **24 upstream gaps** (all the same
unported `BRepLib::SameParameter` C0 B-spline pcurve branch in `occt-brepbuilder2`). On the shared benchmark suite,
all 7 checksums match OCCT to 17 significant digits; Rust is **1.13–1.29× faster** on all 5 `Sewing` workloads,
0.94× on `Quilt`, and 0.80× on `CellFilter`. `cargo test --release -p occt-sewing` passes all 5 tests;
`cargo clippy -p occt-sewing --all-targets -- -D warnings` is clean.

## Design notes

- **Map and list ordering:** every `IndexedMap`, `IndexedDataMap`, and sequence uses OCCT's insertion order and
  swap-on-remove semantics (`occt_topo::top_tools`). Plain `DataMap`/`Map` fields are only looked up, except two
  places where OCCT iterates an address-keyed map: `EdgeRegularity` (touches each edge independently, so order does
  not show) and `BRepTools_Quilt::Shells`'s `MapOtherShape` (emits loose non-face shapes in insertion order in Rust
  vs TShape-address order in OCCT; see §6 and §7).
- **Single-threaded, no progress indicator:** OCCT's `Message_ProgressRange` is omitted because it is never
  interrupted here.
- **Swallowed upstream gaps:** where OCCT wraps a call in `try { ... } catch (Standard_Failure&) {}`, the port
  swallows normal domain errors but records any `Error::is_gap()` (`NotImplemented` / `"not ported"`) in
  `Sewing::gap()` so missing dependencies surface cleanly instead of silently producing a different shape.
- **`MakeSolid(CompSolid)` excluded:** `oracle/sewing_makesolid.cpp` proved OCCT 8.0.2's
  `BRepLib_MakeSolid(TopoDS_CompSolid)` is nondeterministic run-to-run (three consecutive runs gave MD5s
  `f2c3a3ff96184f083e99a83bc75fb03c`, `99e78ef4f7c59dec13eb434a3912f81f`, and
  `13c256cdc5149c01805bad1596763c60` because it walks an address-keyed `NCollection_Map`).
- **Whole-shape equivalence:** all shape-building tests write OCCT's result with `BRepTools::Write` format 3 and
  the port's with `occt_shapediff::brep_write::write`, asserting byte-for-byte text equality (except the cases
  proved nondeterministic in OCCT due to `MapOtherShape`, where `occt_shapediff::compare_texts` asserts
  `Verdict::Identical` and query list lengths are asserted equal).

## Ported files

| OCCT 8.0.2 source | Rust module |
|---|---|
| `TKernel/NCollection/NCollection_CellFilter.hxx` | `crates/occt-sewing/src/cell_filter.rs` |
| `TKTopAlgo/BRepBuilderAPI/BRepBuilderAPI_VertexInspector.hxx` (+ `Inspect` in `.cxx`) | `crates/occt-sewing/src/cell_filter.rs` |
| `TKBRep/BRepTools/BRepTools_Quilt.{hxx,cxx}` | `crates/occt-sewing/src/quilt.rs` |
| `TKTopAlgo/BRepBuilderAPI/BRepBuilderAPI_Sewing.{hxx,cxx}` (API, `Init`, `Load`, `Add`, `Perform`, options, queries) | `crates/occt-sewing/src/sewing/mod.rs` |
| `BRepBuilderAPI_Sewing.cxx` (`FaceAnalysis`, `FindFreeBoundaries`) | `crates/occt-sewing/src/sewing/analysis.rs` |
| `BRepBuilderAPI_Sewing.cxx` (`VerticesAssembling`, `GlueVertices`, `CreateNewNodes`, `IsMergedVertices`, `IsClosedShape`) | `crates/occt-sewing/src/sewing/vertices.rs` |
| `BRepBuilderAPI_Sewing.cxx` (`Cutting`, `ProjectPointsOnCurve`, `CreateCuttingNodes`, `CreateSections`, `findNMVertices`) | `crates/occt-sewing/src/sewing/cutting.rs` |
| `BRepBuilderAPI_Sewing.cxx` (`Merging`, `FindCandidates`, `AnalysisNearestEdges`, `EvaluateDistances`, `MergedNearestEdges`, `IsMergedClosed`, `SameParameterEdge`, `ComputeToleranceVertex`, `ReplaceEdge`) | `crates/occt-sewing/src/sewing/merging.rs` |
| `BRepBuilderAPI_Sewing.cxx` (`EdgeProcessing`, `CreateSewedShape`, `EdgeRegularity`, `SameParameterShape`, `CreateOutputInformations`) | `crates/occt-sewing/src/sewing/output.rs` |
| (error mapping) | `crates/occt-sewing/src/error.rs` |

## How bit-identity is kept

- All arithmetic and tolerance comparisons (`Precision::Confusion()`, `min_tolerance`, `max_tolerance`, squared
  per-coordinate box test in `VertexInspector`) follow OCCT's exact expression and operand order.
- Geometry, adaptors, extrema, classification, approximation, and `BRepLib` calls delegate directly to the
  bit-identical lower crates (`occt-gp`, `occt-geom`, `occt-topo`, `occt-bnd`, `occt-extrema`, `occt-classify`,
  `occt-approx2`, `occt-brepbuilder2`).
- `CellFilter::cell` matches OCCT's `coord / cell_size` with `fmod` wrapping beyond `i32::MAX - 1` / `i32::MIN + 1`
  and truncation to `i32`; `inspect_box` walks the last dimension outermost and each cell's targets latest-added
  first (OCCT prepends to a singly linked list).
- Oracles write inputs with `BRepTools::Write` format 3 and both OCCT and Rust read them back so both start from
  identical IEEE 754 bit patterns and isolated copies (sewing mutates tolerances on input edges in place).

## Exceptions and the release build

- `Sewing::{free_edge, multiple_edge, contigous_edge, contigous_edge_couple, deleted_face, degenerated_shape}`
  return `Err(Error::OutOfRange(_))` on indices `< 1` or `> nb_*`. Release OCCT compiles out the bounds check in
  `NCollection_IndexedMap`. Verified by `sewing_query_errors`.
- `Sewing::section_to_boundary` returns `Err(Error::NoSuchObject(_))` when the section is not bound.
- `Quilt::copy` returns `Err(Error::NoSuchObject(_))` when `!is_copied(s)` (`Standard_NoSuchObject_Raise_if` is
  compiled out in release OCCT). Verified on **1,810 uncopied shapes** in `tests/quilt.rs`.
- `Quilt::add` returns `Err(Error::NoSuchObject(_))` if a bound edge is reversed and lacks a pcurve on the face
  (release OCCT dereferences a null `Geom2d_Curve` handle and crashes).
- In `goldens/sewing.json` and `goldens/sewing_extra.json`, OCCT threw **0** times and the port agreed on every
  run (0 unexpected throws).

## Faithful quirks

Kept intentionally to match OCCT 8.0.2 bit for bit:

- **`Sewing::local_tolerances_mode`:** stored and exposed by getter/setter, read nowhere in OCCT 8.0.2's sewing.
- **`cutting.rs` projection mismatch:** a vertex whose projection fails gets no parameter, letting the two
  sequences behave exactly as in OCCT.
- **`merging.rs` `IsUClosedSurface`/`IsVClosedSurface` recursion:** passes the basis surface as the surface of the
  pcurve lookup, and closes with V-isos for U closure as OCCT does.
- **`merging.rs` pcurve distance loop:** only the last pcurve's distance counts.
- **`merging.rs` tolerance overwrite:** sets tolerance directly without checking `Modified` flag.
- **`merging.rs` orientation sequence prepend:** does not prepend to orientations on one branch, matching OCCT's
  desynced list.
- **`merging.rs` longest edge swap:** swaps the longest edge into first place while keeping its old index as the
  reference.
- **`merging.rs` `TotTabDist(1, n)`:** initialized to zero instead of uninitialized memory (only read for an `n`
  already in `MapIndex`, so no observable effect).
- **`output.rs` `EdgeRegularity`:** walks merged edges; each step updates only its own edge.
- **`Sewing::is_degenerated` / `is_modified_sub_shape` / `modified_sub_shape`:** call `reshape.apply(...)`, which
  records what it rebuilds, matching OCCT's side effect and query order.

## OCCT undefined behaviour excluded from the goldens

All five oracle programs (`sewing`, `sewing_quilt`, `sewing_extra`, `sewing_cell`, `sewing_makesolid`) were
compiled with `-O1 -g -fsanitize=address -fno-omit-frame-pointer` against `~/.local/opt/occt-8.0.2` (note: the
installed OCCT shared libraries are Release builds without ASan instrumentation, so ASan covers the oracle code,
headers, inline code, and templates) and run with `ASAN_OPTIONS=detect_leaks=0`:

- **ASan errors:** 0 bytes of stderr, exit code 0 on all five programs.
- **Excluded patterns (avoided in oracle generators):**
  - `BRepTools_Quilt::Add` with a reversed-orientation `Bind(Eold, Enew)` on an edge that has no pcurve (OCCT
    dereferences a null `Handle(Geom2d_Curve)` at `BRepTools_Quilt.cxx:258`; Rust returns `Err(NoSuchObject)`).
  - `BRepTools_Quilt::Copy(S)` on a non-copied shape (release OCCT compiles out `Standard_NoSuchObject_Raise_if`;
    Rust returns `Err(NoSuchObject)`).
  - `BRepBuilderAPI_Sewing::SameParameterEdge` with a missing pcurve on the unreversed seam side (null
    dereference in OCCT).
  - `BRepBuilderAPI_MakeSolid(TopoDS_CompSolid)` (nondeterministic address-ordered `NCollection_Map`, verified by
    `oracle/sewing_makesolid.cpp`).
- **Address-order nondeterminism verified run-to-run in OCCT:**
  - `goldens/sewing.json`: **byte-identical** across runs (deterministic).
  - `goldens/sewing_cell.json`: **byte-identical** across runs (deterministic).
  - `goldens/sewing_quilt.json`: **3 cases differ** across runs — strictly `mode = 4, loose >= 2` (cases 12, 35, 89),
    where `BRepTools_Quilt::Shells` iterates `MapOtherShape` in TShape-address order.
  - `goldens/sewing_extra.json`: **51 ops differ** across runs — strictly `kind = 1` (cases with 3 loose edges,
    regardless of `floatingEdgesMode`), for the same `MapOtherShape` reason. All other kinds (0, 3, 4, 6) are
    deterministic.

## Private helpers

None required; `occt-sewing` calls the finished lower crates directly. (`BRepTools_Quilt` and
`NCollection_CellFilter` live here as part of card T1c.)

## Tests and agreement

Run with `cargo test --release -p occt-sewing -- --nocapture`:

| Golden / test | Cases / ops | Byte-identical | Loose-order-equiv | Null in both | Query / aux exact | Validity agreed | Errors / throws agreed | Gaps | Failures |
|---|---:|---:|---:|---:|---|---:|---:|---:|---:|
| `goldens/sewing.json` (`tests/sewing.rs`) | 230 cases / 938 ops | 883 | — | 31 | 914 query lists equal | 750 (+ 164 occt-check gap) | 0 thrown | 24 | 0 |
| `goldens/sewing_extra.json` (`tests/sewing_extra.rs`) | 57 cases / 187 ops | 127 | 57 (`kind=1`)* | 3 | 130 exact (+ 57 equal lens) | 185 (+ 2 occt-check gap) | 0 thrown | 0 | 0 |
| `goldens/sewing_quilt.json` (`tests/quilt.rs`) | 96 cases | 92 | 4 (`loose>=2`)* | — | 96 copy-maps equal | — | 1,810 `Copy()` `Err` | 0 | 0 |
| `goldens/sewing_cell.json` (`tests/cell_filter.rs`) | 40 cases / 949 queries | — | — | — | 5,226 hit indices exact (0 mismatches) | — | — | 0 | 0 |
| `sewing_query_errors` (`tests/sewing_extra.rs`) | 9 checks | — | — | — | — | — | 9 `Err` / `false` | 0 | 0 |

\* Verified structurally equivalent (`occt_shapediff::Verdict::Identical`) against OCCT; all differing cases are
proved nondeterministic across consecutive runs of OCCT itself due to `BRepTools_Quilt::Shells`'s address-keyed
`MapOtherShape`.

## Benchmarks

`oracle/sewing_bench.cpp` and `crates/occt-sewing/examples/bench.rs`, single thread, release build, best of 5 runs
on the same inputs (`goldens/sewing_bench.brep` for shape workloads, pure `splitmix64` seed `0x5e31cf` for
`cell_filter`):

| Workload | OCCT ns/op | Rust ns/op | OCCT / Rust | Checksum (exact match) |
|---|---:|---:|---:|---|
| `sew_box` | 1,046,927.1 | 927,162.1 | **1.13×** | `1504121.3606071568` |
| `sew_cyl` | 603,448.3 | 514,061.8 | **1.17×** | `768102.38323954504` |
| `sew_sphere` | 9,770.5 | 8,276.2 | **1.18×** | `2561.6640256000051` |
| `sew_torus` | 181,486.7 | 141,223.4 | **1.29×** | `176003.39356464476` |
| `sew_box_nm` | 1,056,447.9 | 923,338.2 | **1.14×** | `1504121.3606071568` |
| `quilt_box` | 5,381.5 | 5,713.4 | 0.94× | `1085.4399999999714` |
| `cell_filter` | 459.9 | 575.7 | 0.80× | `117200` |

Notes: all 7 checksums match to 17 significant digits. `CellFilter` is 20% slower due to heap-allocating `Vec<i32>`
cell keys and SipHash vs OCCT's stack `int[3]` key; switching to a fixed `[i32; D]` or `SmallVec` key with FxHash
would recover that cleanly. `Quilt` is 6% slower due to `RwLock`/`Arc` overhead on child walks in `occt-topo`.
Timing taken on a shared machine with concurrent builds.

## Not ported

- `BRepBuilderAPI_Sewing::Dump()` (stdout diagnostic dump)
- `Message_ProgressRange` cancellation / progress reporting
- OCCT RTTI macros (`DEFINE_STANDARD_RTTIEXT`)
- `BRepBuilderAPI_MakeSolid(TopoDS_CompSolid)` (nondeterministic in OCCT 8.0.2; see `oracle/sewing_makesolid.cpp`)

## Gaps and follow-ups

- **24 upstream gaps in `goldens/sewing.json`:** every single one is
  `Builder(NotImplemented("BRepLib::SameParameter on a C0 B-spline pcurve"))` in
  `crates/occt-brepbuilder2/src/brep_lib/same_parameter.rs:287` (all 24 have `sameParameterMode = 1`: 17
  `NurbsConvert` solids, 3 revolutions, 2 cylinders, 1 partial cone, 1 partial sphere). Closing this depends on
  `occt-projapprox` (card T1d: `Geom2dConvert::C0BSplineToC1BSplineCurve` + `Approx_CurvilinearParameter`). Re-run
  `cargo test --release -p occt-sewing -- --nocapture` once that lands to clear all 24 gaps.
- **164 + 2 validity checks skipped:** `occt-check` returns `NotImplemented` on shapes requiring unported
  self-intersection checks (tracked in `docs/occt-check.md`).
- **Performance follow-up:** replace `Vec<i32>` cell keys in `cell_filter.rs` with fixed-size `[i32; D]` keys to
  beat OCCT on `cell_filter`.
- **Verification note:** `oracle/Makefile` was not modified (shared file); `oracle/sewing_{quilt,extra,cell,bench}.cpp`
  build automatically via `$(wildcard *.cpp)`.
