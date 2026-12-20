# occt-shapeanalysis

Rust port of Open CASCADE Technology (OCCT) 8.0.2 `TKShHealing/{ShapeExtend, ShapeBuild, ShapeAnalysis}` (Milestone 7a: healing and meshing foundation). Across 3 deterministic goldens (1,388 cases, 355 KB total) and 11 integration tests, **7,044 / 7,044 floating-point values are bit-identical (100.00%, worst 0 ulps)**, all discrete flags/counts/orders match exactly, `cargo clippy -p occt-shapeanalysis --all-targets -- -D warnings` is clean, all 3 oracles pass AddressSanitizer cleanly, and all 8 paired benchmarks produce identical checksums (Rust/OCCT ratio 0.56×–1.45×; median 1.015×).

## Design notes

- **Reusing existing workspace crates**: `occt-shapeanalysis` builds on `occt-gp`, `occt-math`, `occt-bspl`, `occt-geom`, `occt-topo`, `occt-brepadaptor`, `occt-brepbuilder`, `occt-brepbuilder2`, `occt-extrema`, `occt-extrema2`, `occt-int2d`, `occt-bnd`, `occt-gprop`, `occt-convert`, and `occt-shapediff`. No other crate was modified.
- **`ShapeBuild_ReShape` wraps `occt_brepbuilder2::reshape::ReShape`**: delegates topology rewriting and `Status` tracking directly to the existing port while exposing the `ShapeBuild_ReShape` API (`Status(ShapeExtend_Status)` decoding, `apply`, `remove`, `replace`, etc.).
- **1-based OCCT indexing**: `WireData`, `WireOrder`, `CompositeSurface`, and `ShapeAnalysisWire` preserve OCCT's 1-based rank conventions (including negative edge indices in `WireData::edge(num)` returning the reversed edge).
- **Default `chained = true` in `WireData`**: `ShapeExtend_WireData(wire, chained = true, manifold = true)` defaults to raw `TopoDS_Iterator` order; all internal callers matching OCCT defaults (`ShapeAnalysis::OuterWire`, `ShapeAnalysis::IsOuterBound`, `ShapeAnalysis_Wire::init_wire`/`load_wire`, and `split_wire`) pass `chained = true`.
- **Serialized `.brep` round-trip in topology oracle**: `BRepTools::Write` formats doubles with precision 15 (e.g. `2*pi` writes as `6.28318530717959`), so `oracle/shapeanalysis_topo.cpp` round-trips shapes through `BRepTools::Write`/`Read` before analysis so both OCCT and Rust evaluate the exact same input bits. Similarly, `oracle/shapeanalysis_extend.cpp` writes the raw unnormalized `(dx, dy)` for `TransformPCurve` line directions so both sides normalize once.

## Ported files

| OCCT 8.0.2 source (`TKShHealing/`) | Rust module (`crates/occt-shapeanalysis/src/`) |
|---|---|
| `ShapeExtend.{hxx,cxx}`, `ShapeExtend_Status.hxx`, `ShapeExtend_Parametrisation.hxx`, `ShapeExtend_BasicMsgRegistrator.{hxx,cxx}` | `shape_extend/mod.rs` |
| `ShapeExtend_ComplexCurve.{hxx,lxx,cxx}` | `shape_extend/complex_curve.rs` |
| `ShapeExtend_CompositeSurface.{hxx,lxx,cxx}` | `shape_extend/composite_surface.rs` |
| `ShapeExtend_WireData.{hxx,cxx}` | `shape_extend/wire_data.rs` |
| `ShapeBuild.{hxx,cxx}` (`PlaneXOY`) | `shape_build/mod.rs` |
| `ShapeBuild_Vertex.{hxx,cxx}` | `shape_build/vertex.rs` |
| `ShapeBuild_Edge.{hxx,cxx}` | `shape_build/edge.rs` |
| `ShapeBuild_ReShape.{hxx,cxx}` | `shape_build/reshape.rs` |
| `ShapeAnalysis.{hxx,cxx}` (static utils) | `shape_analysis/mod.rs` |
| `ShapeAnalysis_Curve.{hxx,cxx}` | `shape_analysis/curve.rs` |
| `ShapeAnalysis_Edge.{hxx,cxx}` | `shape_analysis/edge.rs` |
| `ShapeAnalysis_FreeBounds.{hxx,lxx,cxx}` | `shape_analysis/free_bounds.rs` |
| `ShapeAnalysis_ShapeContents.{hxx,lxx,cxx}` | `shape_analysis/shape_contents.rs` |
| `ShapeAnalysis_ShapeTolerance.{hxx,cxx}` | `shape_analysis/shape_tolerance.rs` |
| `ShapeAnalysis_Shell.{hxx,cxx}` | `shape_analysis/shell.rs` |
| `ShapeAnalysis_Surface.{hxx,lxx,cxx}` | `shape_analysis/surface.rs` |
| `ShapeAnalysis_TransferParameters.{hxx,cxx}`, `ShapeAnalysis_TransferParametersProj.{hxx,cxx}` | `shape_analysis/transfer_parameters.rs` |
| `ShapeAnalysis_Wire.{hxx,lxx,cxx}` | `shape_analysis/wire.rs` |
| `ShapeAnalysis_WireOrder.{hxx,cxx}` | `shape_analysis/wire_order.rs` |

## How bit-identity is kept

- Exact operation order matching OCCT C++ source; no `mul_add` / FMA.
- Exact `BRepLib_ValidateEdge` formula in `ShapeAnalysis_Edge::CheckSameParameter` (`validate_edge_approx`): sample parameter `((nb - i) * f + i * l) / nb` and `UpdateTolerance` margin factor `* 1.00001`.
- Same `adjust_by_period` / `adjust_to_period` guard (`d <= 0.5 * p`, `p < 1e-100`, `(if diff > 0 { -p } else { p }) * (d / p + 0.5).floor()`).
- Oracles compiled with `-ffp-contract=off -fno-fast-math`, matching `oracle/Makefile`.
- `serde_json` enabled with `float_roundtrip` feature so `%.17g` golden values round-trip identically.

## Exceptions and the release build

- `ShapeBuild_Edge::transform_pcurve` on a degenerate line (`first == last`): OCCT's prebuilt release `libTKShHealing.so` is compiled with `No_Exception`, so the `gp_Dir2d(0, 0)` construction guard inside `TransformPCurve` is compiled out and produces `NaN` (`"e": 0` in the oracle). Rust returns `Err(Error::Construction(...))`.
- `ShapeBuild_Edge::make_edge_curve_params` with `first == last`: OCCT's `BRepBuilderAPI_MakeEdge` catches its internal error and yields an empty edge (`"e": 0`). Rust returns `Err(...)`.
- `ShapeAnalysis::is_outer_bound` for multi-wire faces (`nbw != 1`) and `FreeBounds::from_shape_toler` (non-shared constructor) explicitly return `Err(Error::NotImplemented)` because their dependencies (`occt-classify` / `occt-sewing`) are not in this crate's dependency list.
- `ShapeAnalysis_Wire::check_order(true, false)` on an unloaded wire sets `Status::Fail2` and returns `false` (matches OCCT `edge_wire_err` golden case).

## Faithful quirks

Kept verbatim to match OCCT 8.0.2:

- `ShapeExtend_WireData::add_wire_data` (`ShapeExtend_WireData.cxx:373,377`): calls `wire.edge(i)` instead of `wire.nonmanifold_edge(i)` when `!manifold_mode`.
- `ShapeExtend_CompositeSurface::copy`: initializes the copy with `Parametrisation::Natural` even if the original used custom joints.
- `ShapeAnalysis_ShapeTolerance::in_tolerance` (`ShapeAnalysis_ShapeTolerance.cxx:149`): checks `tol >= valmax` instead of `<= valmax` for vertices; the recursive shell branch (`:172`) passes `ShapeEnum::Shell` on faces.
- `ShapeAnalysis_ShapeTolerance::init_tolerance`: only resets `nb_tol` and `tols[1]`.
- `ShapeAnalysis_ShapeContents::perform`: appends `face` (not `edge`) to `trimmed3d_sec` / `offset_curve_sec` / `trimmed2d_sec`.
- `ShapeAnalysis_Shell::check_oriented_shells`: returns `true` only when a bad shell is *newly added* to `shells`.
- `ShapeAnalysis_WireOrder::perform`: `gap` field remains `0.0`; loop merging uses `(direct_dist < tol2) || (direct_dist < 2.0 * reverse_dist)`.
- `ShapeAnalysis_WireOrder::set_chains`: preserves OCCT's exact `f13d`/`l13d` update.
- `ShapeAnalysis_WireOrder::set_couples`: no-op (unimplemented in OCCT 8.0.2).
- `ShapeAnalysis_Edge::check_same_parameter`: multiplies `maxdev` by `1.00001` matching `BRepLib_ValidateEdge::UpdateTolerance`.

## OCCT undefined behaviour excluded from the goldens

All three oracles were built with `-fsanitize=address -g -O1 -ffp-contract=off -fno-fast-math` and executed with `ASAN_OPTIONS=detect_leaks=0`:

- `oracle/shapeanalysis_extend.cpp`: clean (initial oracle bug `auto grid = new NCollection_HArray2<...>` caused heap-use-after-free when wrapped by `occ::handle`; fixed to `occ::handle<NCollection_HArray2<...>> grid = new ...`).
- `oracle/shapeanalysis_geom.cpp`: clean.
- `oracle/shapeanalysis_topo.cpp`: clean.

No OCCT undefined behaviour was found in the exercised paths; no cases needed exclusion.

## Private helpers

- `validate_edge_approx` in `shape_analysis/edge.rs` mirrors `BRepLib_ValidateEdge::processApprox` + `UpdateTolerance` (belongs in `occt-brepbuilder` / `occt-breplib`).
- `abscissa_length_brep` / `abscissa_length_brep_range` in `shape_analysis/edge.rs` wrap `GeomAdaptorCurve` for `AbscissaPoint` because `BRepAdaptorCurve` does not yet implement `GcCurve` in `occt-brepbuilder2`.
- `is_periodic_3d` / `is_periodic_2d` in `shape_build/edge.rs` unwrap `Offset`/`Trimmed` curves (small candidate for `occt-geom`).

## Tests and agreement

Run with `cargo test --release -p occt-shapeanalysis -- --nocapture`: **11 passed, 0 failed** (5 in `extend_build`, 4 in `geom_wireorder`, 2 in `topo`).

| Golden | Size | Cases | Test | Values compared | Bit-identical | Worst ulps | Errors / discrete |
|---|---:|---:|---|---:|---:|---:|---|
| `goldens/shapeanalysis_extend.json` | 119 KB | 341 | `extend_status` | — | — | — | 19/19 statuses, 9 flags each |
| | | | `extend_composite_surface` | 2,171 | 2,171 (100.00%) | 0 | `pi`, `pj`, `uc`, `vc`, `chg`, `ok1`, `ok2` exact |
| | | | `build_combine_vertex` | 820 | 820 (100.00%) | 0 | — |
| | | | `build_transform_pcurve_line` | 400 | 400 (100.00%) | 0 | line (40) + bezier (10) + 2 error cases (`is_err()`) |
| | | | `extend_wire_data_and_reshape` | — | — | — | 3 faces + box reshape counts & `Done3`/`Done4` exact |
| `goldens/shapeanalysis_geom.json` | 212 KB | 1,029 | `geom_adjust_period` | 609 | 609 (100.00%) | 0 | — |
| | | | `geom_curve_ops` | 1,492 | 1,492 (100.00%) | 0 | `pl`/`cl`/`pe`/`ok`/seam index exact |
| | | | `geom_surface_ops` | 735 | 735 (100.00%) | 0 | `nbs`/`uc`/`vc` exact |
| | | | `geom_wire_order` | 600 | 600 (100.00%) | 0 | status, ordering, chains exact |
| `goldens/shapeanalysis_topo.json` | 24 KB | 18 | `topo_shape_suite` | 30 | 30 (100.00%) | 0 | 5 shapes: tol counts, 33 `ShapeContents`, shell, free bounds exact |
| | | | `topo_face_wire_edge` | 187 | 187 (100.00%) | 0 | 11 faces: all wire/edge flags, `is_out`, `connect_edges`, `edge_wire_err` (`"e":1`), 2 `NotImplemented` checks |
| **Total** | **355 KB** | **1,388** | **11 tests** | **7,044** | **7,044 (100.00%)** | **0** | **all discrete & error cases agreed** |

## Benchmarks

Single-threaded, best of 5 runs, `N = 1024`, splitmix64 seed `0x5ABE4C0001` (`oracle/shapeanalysis_bench.cpp` vs `crates/occt-shapeanalysis/examples/bench.rs`). Concurrent background builds can add noise; all checksums are bit-identical between Rust and OCCT.

| Operation | OCCT (ns/op) | Rust (ns/op) | Ratio (Rust/OCCT) | Checksum (equal) |
|---|---:|---:|---:|---|
| `adjust_by_period` | 2.37 | 2.51 | 1.06× | `4.15339550621144939e+05` |
| `combine_vertex` | 42.72 | 62.07 | 1.45× | `3.68043993963344838e+05` |
| `composite_surf_d0` | 59.49 | 59.67 | 1.00× | `4.64051600837718346e+05` |
| `composite_surf_d1` | 68.44 | 79.29 | 1.16× | `1.24305879771498992e+05` |
| `wire_order_perform` | 1090.24 | 607.02 | 0.56× | `1.08544000000000000e+07` |
| `curve_project_bezier` | 4885.78 | 5016.85 | 1.03× | `2.97091402882296425e+04` |
| `surf_uv_cylinder` | 80.78 | 60.57 | 0.75× | `4.70103322366180364e+04` |
| `surf_uv_torus` | 137.02 | 98.96 | 0.72× | `1.31978535356726607e+04` |

## Not ported and gaps / follow-ups

- `ShapeAnalysis_FreeBounds(shape, toler, ...)` (non-shared constructor): requires `BRepBuilderAPI_Sewing` (`occt-sewing`, not a dependency); returns `Err(Error::NotImplemented)`. Shared-mode constructor and all static utilities (`connect_edges_to_wires`, `connect_wires_to_wires`, `split_wires`, `dispatch_wires`) are ported.
- `ShapeAnalysis::IsOuterBound` for multi-wire faces (`nbw != 1`): requires `BRepTopAdaptor_FClass2d` (`occt-classify`, not a dependency); returns `Err(Error::NotImplemented)`.
- `ShapeBuild_Edge::transform_pcurve` conic approximation branch: uses `geom2d_convert::curve_to_bspline_curve` (`QuasiAngular`) instead of `Geom2dConvert_ApproxCurve` (`occt-projapprox`, not a dependency).
- `ShapeAnalysis_Wire::check_self_intersecting_edge`: calls `GInter::perform_domains(&ac, &domain, &ac, &domain, ...)` because `occt-int2d` does not yet expose single-curve self-intersection.
- `occt-brepbuilder2`: implement `GcCurve` for `BRepAdaptorCurve` so `shape_analysis/edge.rs` can drop its `GeomAdaptorCurve` wrapper helper.
- `occt-topo`: guard `brep::tool::curve` or document null-edge preconditions consistently across callers.
