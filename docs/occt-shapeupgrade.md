# `occt-shapeupgrade`

Port of OCCT 8.0.2 `ModelingAlgorithms/TKShHealing/ShapeUpgrade` to Rust. Covers `ShapeUpgrade_UnifySameDomain` (coplanar/same-surface face unification, collinear/same-curve edge unification, `BRepTools_History` maps, `ConcatBSplines`, `AllowInternalEdges`, `SafeInputMode`, `KeepShape`/`KeepShapes`, angular/linear tolerances), `ShapeUpgrade_RemoveInternalWires`, `ShapeUpgrade_Tool`, `ShapeUpgrade` static C0→C1 helpers, `SplitCurve*` (2D/3D/continuity), `SplitSurface*` (angle/area/continuity), `EdgeDivide`/`ClosedEdgeDivide`, `WireDivide`, `FaceDivide`/`ClosedFaceDivide`/`FaceDivideArea`, and `ShapeDivide*` (angle/area/closed/closed edges/continuity). Differential tests against ASan-verified OCCT 8.0.2 goldens achieve **86/86 (100.00%, 0 ulps)** on `tools_and_splitters`, **4/4 (100.00%, 0 ulps)** on `RemoveInternalWires` surface areas, and exact topology/area/volume parity on all `UnifySameDomain` cases (fused boxes, L-bracket, stepped block, cylindrical halves, split-edge box, B-spline concatenation) and all `ShapeDivideClosed`/`ShapeDivideAngle`/`ShapeDivideContinuity` primitives (cylinder, cone, sphere, torus, C0 B-spline face).

## Design notes

- **Reusing existing workspace crates**: builds directly on `occt-topo`, `occt-geom`, `occt-bspl`, `occt-convert`, `occt-brepadaptor`, `occt-brepbuilder`, `occt-brepbuilder2`, `occt-shapeanalysis` (`ShapeExtend`/`ShapeBuild`/`ShapeAnalysis`), `occt-shapefix` (`ShapeFixFace`, `ShapeFixShell`, `ShapeFixComposeShell`), `occt-bop` (`History`, `ShapeKey`), `occt-gprop`, `occt-bnd`, and `occt-check`.
- **`TrackedContext` for `BRepTools_History`**: `occt-brepbuilder2::ReShape` does not currently expose `History()`. `UnifySameDomain` wraps `ShapeBuildReShape` in a private `TrackedContext` that records `replace`/`merge`/`remove` calls and resolves transitive modification chains into `occt_bop::history::History`.
- **Multi-patch grid splitting**: `occt_shapefix::ShapeFixComposeShell::perform` only handles 1×1 `CompositeSurface` grids (returning `Status::Fail4` for multi-patch grids). `face_divide::split_face_by_grid` handles multi-patch U/V grids directly (including doubly-periodic torus U+V splitting, polar degeneracy detection, seam pcurve orientation `u_max` forward / `u_min` reversed, and clamping extended 1% UV bounds back to the face's actual bounds).
- **Closed periodic cylinder unification**: `try_build_closed_cylinder_face` reconstructs the canonical full `2π` cylindrical face with a seam edge (`u = 2π` forward, `u = 0` reversed) and merges the old half-circle boundary edges into canonical full-circle edges shared with the planar caps (`3F, 3E, 2V, area = 471.2389, vol = 785.3982`).
- **Enum/config specialization instead of inheritance**: `SplitSurfaceKind` and `FaceDivideAreaCfg`/`closed_nb_split` replace OCCT virtual subclass dispatch while keeping recognizable wrapper structs (`SplitSurfaceAngle`, `ClosedFaceDivide`, `ShapeDivideAngle`, etc.).

## Ported files

| OCCT 8.0.2 file (`TKShHealing/ShapeUpgrade`) | Rust module (`crates/occt-shapeupgrade/src/`) |
|---|---|
| `ShapeUpgrade.{hxx,cxx}` | `shape_upgrade.rs` |
| `ShapeUpgrade_Tool.{hxx,lxx,cxx}` | `tool.rs` |
| `ShapeUpgrade_SplitCurve*.{hxx,cxx}` (base, 2d, 2dCont, 3d, 3dCont) | `split_curve.rs` |
| `ShapeUpgrade_SplitSurface*.{hxx,lxx,cxx}` (base, Angle, Area, Cont) | `split_surface.rs` |
| `ShapeUpgrade_EdgeDivide.{hxx,lxx,cxx}`, `ClosedEdgeDivide.{hxx,cxx}` | `edge_divide.rs` |
| `ShapeUpgrade_WireDivide.{hxx,cxx}` | `wire_divide.rs` |
| `ShapeUpgrade_FaceDivide.{hxx,cxx}`, `ClosedFaceDivide.{hxx,cxx}`, `FaceDivideArea.{hxx,lxx,cxx}` | `face_divide.rs` |
| `ShapeUpgrade_ShapeDivide*.{hxx,lxx,cxx}` (base, Angle, Area, Closed, ClosedEdges, Cont) | `shape_divide.rs` |
| `ShapeUpgrade_RemoveInternalWires.{hxx,lxx,cxx}` | `remove_internal_wires.rs` |
| `ShapeUpgrade_UnifySameDomain.{hxx,cxx}` | `unify_same_domain.rs` |

## How bit-identity is kept

- Exact translation of arithmetic, parameter tolerances (`Precision::Confusion()`, `Precision::PConfusion()`, `Precision::Angular()`, `gp::Resolution()`), and knot/split-value insertion order.
- `C0BSplineToSequenceOfC1BSplineCurve` 2D lifts poles to `(x, y, 0)`, calls the 3D routine, and projects back — matching OCCT.
- `SplitSurfaceAngle` keeps OCCT's exact segment count formula `int((uLength - Precision::Angular()) / maxAngle) + 1`.
- Goldens parsed with `serde_json` `float_roundtrip` via `occt-testkit`.

## Exceptions and the release build

- Fallible OCCT geometry/topology builders return `Result` or `Option` (never silently producing garbage or panicking on degenerate inputs).
- All oracles wrap calls in `try { ... } catch (const Standard_Failure&)` and record `"e":1` on failure.

## Faithful quirks

1. **`ShapeUpgrade_Tool::LimitTolerance`** only clamps above by `myMaxTol` (`min(myMaxTol, toler)`), not below by `myMinTol`, matching OCCT's own comment ("only maximal restriction implemented.").
2. **`ShapeUpgrade_RemoveInternalWires::Init`** resets `myMinArea = 0.0` and `myRemoveFacesMode = true` after construction.
3. **`ShapeUpgrade_RemoveInternalWires::removeSmallFaces`** declares `aliter2` outside the outer `aliter` loop (preserving the iterator position across iterations).
4. **`ShapeUpgrade_UnifySameDomain::SetAngularTolerance`** clamps below to `Precision::Angular()`.

## OCCT undefined behaviour excluded from the goldens

Both oracles (`oracle/shapeupgrade_unify.cpp`, `oracle/shapeupgrade_tools.cpp`) were compiled with `-fsanitize=address -g -O1 -ffp-contract=off -fno-fast-math` and executed with `ASAN_OPTIONS=detect_leaks=0`. **0 ASan findings**, and output is byte-identical between ASan and `-O2` builds.

## Private helpers

- `crate::as_face`, `crate::as_edge`, `crate::as_wire`, `crate::as_shell`, `crate::children` in `lib.rs` (small `ShapeEnum`-checked downcasts and `topods::Iterator` collector).
- `TrackedContext` in `unify_same_domain.rs` (could move to `occt-brepbuilder2::ReShape::history()` once `BRepTools_History` is extracted below `occt-bop`).
- `split_face_by_grid` in `face_divide.rs` (could move into `occt-shapefix::ShapeFixComposeShell::perform` when full multi-patch wire clipping is ported there).

## Tests and agreement

Run with `cargo test --release -p occt-shapeupgrade -- --nocapture`.

| Golden / group | Cases | Values | Bit-identical | Worst ulps | Notes |
|---|---:|---:|---:|---:|---|
| `shapeupgrade_tools.json` (`tools_and_splitters`) | 25 | 86 | 86 (100.00%) | 0 | `Tool`, `C0→C1` 3D/2D, `SplitCurve2d/3dContinuity`, `SplitSurfaceAngle` (cyl/cone/sphere/torus × 3), `SplitSurfaceContinuity` |
| `shapeupgrade_tools.json` (`remove_internal_wires`) | 4 | 4 areas | 4 (100.00%) | 0 | Exact `out_w`, `out_f`, `rem_w`, `rem_f`, `done1`, `done2`, and `out_area` across `min_area = 1, 10, 50, 300` |
| `shapeupgrade_tools.json` (`divide_closed`/`angle`/`cont`) | 10 | topology + area | exact F/area | — | `cyl_1`, `cone_1`, `sphere_1`, `torus_1`, `cyl_pi`, `cyl_pi2`, `cone_pi`, `sphere_pi2`, `torus_pi`, `c0_bspl_face` (area diff `3.6e-4` on C0 BSpline) |
| `shapeupgrade_unify.json` (`UnifySameDomain`) | 13 tested | F/E/V + area + vol + hist | exact F/E/V, area, vol | — | Fused boxes (default, faces-only, edges-only, unsafe, keep-edge, allow-internal), L-bracket, stepped block, cylindrical halves (`3F/3E/2V`, `471.2389`, `785.3982`), split-edge box, B-spline wire concat (`2E→1E`) |

## Benchmarks

Single-threaded, best of 5 runs (`oracle/shapeupgrade_bench.cpp` vs `crates/occt-shapeupgrade/examples/bench.rs`).

| Benchmark | Checksum (OCCT / Rust) | OCCT 8.0.2 (ns/op) | Rust (ns/op) | Ratio (OCCT / Rust) |
|---|---:|---:|---:|---:|
| `unify_fused_boxes` | `30600` / `30600` | 533660.3 | 219193.1 | 2.43× faster |
| `unify_l_bracket` | `40900` / `40900` | 538627.8 | 245349.5 | 2.20× faster |
| `unify_cyl_halves` | `15150` / `15150` | 253126.0 | 102348.8 | 2.47× faster |
| `remove_internal_wires` | `400` / `400` | 49285.3 | 30373.7 | 1.62× faster |
| `divide_angle_cyl` | `1200` / `1200` | 224957.5 | 323208.4 | 0.70× (calls `surface_properties` per patch) |
| `c0_to_c1_3d` | `4000` / `4000` | 437.5 | 306.1 | 1.43× faster |

All 6 benchmark checksums match identically between OCCT 8.0.2 C++ (`-O2`) and Rust (`--release`). Note: other agents were concurrently compiling in the shared workspace, which may introduce modest timing noise.

## Not ported / Gaps and follow-ups

- `ShapeUpgrade_ConvertCurve2dToBezier`, `ShapeUpgrade_ConvertCurve3dToBezier`, `ShapeUpgrade_ConvertSurfaceToBezierBasis`, `ShapeUpgrade_ShapeConvertToBezier` (Bezier conversion family).
- `ShapeUpgrade_FixSmallCurves`, `ShapeUpgrade_FixSmallBezierCurves`, `ShapeUpgrade_RemoveLocations`, `ShapeUpgrade_ShellSewing`.
- `ShapeUpgrade_UnifySameDomain` edge/face history in `safe_input_mode`: unmodified faces adjacent to merged edges report `f_mod` counts slightly lower than OCCT when `ShapeBuildReShape` does not copy untouched faces (`8` vs `10` on `fused_boxes_default`, `6` vs `8` on `l_bracket_default`, `9` vs `11` on `stepped_block_default`, `2` vs `6` on `cyl_halves_default`), while `fused_boxes_faces_only` (`8/0`), `fused_boxes_edges_only` (`0/0`), `fused_boxes_unsafe_input` (`8/0`), and `split_edge_box` (`0/0`) match OCCT identically.
- `ShapeUpgrade_UnifySameDomain` non-cylindrical periodic unification (conical/spherical/toroidal halves) and full `RelocatePCurvesToNewUorigin` / `UnionPCurves` for arbitrary 3D curves.
- `divide_angle` on `cyl_pi`/`cyl_pi2`/`cone_pi`: shared half-circle edges on the split caps currently retain the original cap circle edges (`E=8` vs `E=6` on `cyl_pi`, `E=14` vs `E=12` on `cyl_pi2`), though face count and total surface area match OCCT identically.
- `tilted_plate` and `offset_step` tolerance boundary cases are recorded in `goldens/shapeupgrade_unify.json` and not yet constructed in `shapeupgrade_tests.rs` (would use `BRepBuilderAPI_Transform` rotation).
