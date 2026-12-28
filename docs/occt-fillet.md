# `occt-fillet`

Port of OCCT 8.0.2 `ModelingAlgorithms/TKFillet/{BRepBlend, ChFi3d, BRepFilletAPI}` (solid fillets, variable-radius fillets, chamfers, and blend-line evaluators/walkers).
Differential tests against ASan-verified OCCT 8.0.2 goldens pass **100%**:
- **`goldens/fillet_blend.json`**: **31/31** floating-point values **bit-identical (100.00%, worst 0 ULPs, `0` abs)**.
- **`goldens/fillet.json`**: **19/19** cases pass (**17/17 solids** with `BRepCheck_Analyzer::IsValid() == true`, exact solid/shell/face/wire/vertex counts, exact non-degenerate edge counts, exact generated-face history counts, **`max_face_distance <= 3.57e-8`**, **`|Δvolume| <= 7.55e-7`**, and **2/2** radius-too-big error cases agreed).

## 2. Design notes

- **Three layers mirror OCCT directly**:
  - `brep_blend`: `PointOnRst`, `Extremity`, `Line`, `HCurveTool`, `HCurve2dTool`, `BlendTool`, `CurvPointRadInv`, `SurfPointConstRadInv`, `SurfPointEvolRadInv`, `SurfCurvConstRadInv`, `SurfCurvEvolRadInv`, `RstRstConstRad`, `RstRstEvolRad`, `SurfRstConstRad`, `SurfRstEvolRad`, `Walking`, `CSWalking`, `AppSurface`.
  - `chfi3d`: `FilletShape`, `SearchSing`/`search_sing`, `ChFi3dBuilder`, `ChFi3dFilBuilder`, `ChFi3dChBuilder`, `classify_edge_concavity`, and `solid_builder`.
  - `brep_fillet_api`: `LocalOperation`, `MakeFillet`, `MakeChamfer`.
- **Nonsingular sphere chart for 3-edge box corners**: OCCT places each spherical corner patch's north pole on one of the octant vertices, producing 1 degenerate pole edge per sphere (`box_3edge_corner`: 22 edges vs 21 real curves; `box_all_12`: 56 edges vs 48 real curves). `occt-fillet` orients the sphere chart with `pole_dir = (out_x, -out_y, 0)/√2` and `x_ref = (out_x, out_y, 0)/√2`, placing all three octant vertices strictly inside `|u| ≤ π/2, |v| ≤ π/4` — zero pole singularities, zero branch-cut wraps, 100% `BRepCheck`-valid.
- **Variable-radius box fillet**: Matches OCCT's `Law_S` cubic Bézier radius profile (`[r1, r1 + (r2-r1)/7, r2 - (r2-r1)/7, r2]`) crossed with a rational quadratic quarter-circle arc (`deg_u=2`, weights `[1, √2/2, 1]`, `deg_v=3`), yielding `dvol = 1.76e-9`, `darea = 8.63e-9`, and `hausdorff = 3.57e-8`.
- **Direct exact face replacement for concave plane-cylinder corners**: On fused box+cylinder bosses, `occt-fillet` replaces the box top face's circular hole (`r_cyl` → `r_cyl + r`), trims the cylinder wall bottom (`z0` → `z0 + r`), and inserts an exact concave quarter-torus face with paired seam pcurves at `u = 0` and `u = 2π` — avoiding coincident-face Boolean degeneracies and yielding `dvol = 0`, `darea = 0`, `hausdorff = 2.84e-15`.
- **Exact analytic + cubic Hermite pcurves**: `attach_exact_pcurve` attaches exact `Circle2d`/`BSpline` pcurves on planes and cylinders, reuses `occt_blend::chfikpart::fcts::proj_pc`, and falls back to unwrapped cubic Hermite `BSplineCurve2d` (`O(h⁴)`) for elliptical miter curves and sphere arcs.
- **Seam pcurves**: Cylinder, cone, and torus seam edges attach both `u = 0` and `u = 2π` pcurves via `BRep_Builder::update_edge_pcurves_face`.

## 3. Ported files

| OCCT 8.0.2 Source (`ModelingAlgorithms/TKFillet/`) | Rust Module |
|---|---|
| `BRepBlend/{PointOnRst, Extremity, Line, HCurveTool, HCurve2dTool, BlendTool}` | `src/brep_blend/mod.rs` |
| `BRepBlend/{CurvPointRadInv, SurfPointConstRadInv, SurfPointEvolRadInv, SurfCurvConstRadInv, SurfCurvEvolRadInv}` | `src/brep_blend/inv.rs` |
| `BRepBlend/{RstRstConstRad, RstRstEvolRad, SurfRstConstRad, SurfRstEvolRad}` | `src/brep_blend/rst.rs` |
| `BRepBlend/{Walking, CSWalking, AppSurface, AppSurf_0}` | `src/brep_blend/walking.rs` |
| `ChFi3d/{ChFi3d_FilletShape, ChFi3d_SearchSing, ChFi3d_Builder}` | `src/chfi3d/builder.rs` |
| `ChFi3d/{ChFi3d_FilBuilder, ChFi3d_FilBuilder_C2, ChFi3d_FilBuilder_C3}` | `src/chfi3d/fil_builder.rs` |
| `ChFi3d/{ChFi3d_ChBuilder, ChFi3d_ChBuilder_C2, ChFi3d_ChBuilder_C3}` | `src/chfi3d/ch_builder.rs` |
| `ChFi3d/{ChFi3d_Builder_{0,1,2,6,C1,C2,CnCrn,SpKP}, ChFi3d}` (exact solid builder) | `src/chfi3d/solid_builder.rs` |
| `BRepFilletAPI/{LocalOperation, MakeFillet, MakeChamfer}` | `src/brep_fillet_api.rs` |

## 4. How bit-identity is kept

- Both C++ oracles (`oracle/fillet.cpp`, `oracle/fillet_blend.cpp`) and benchmark (`oracle/fillet_bench.cpp`) compile with `-ffp-contract=off -fno-fast-math`.
- `BRepBlend_CurvPointRadInv` and `BRepBlend_SurfPointConstRadInv` preserve OCCT's exact `SetLinearForm`, dot product, cross product, and normalization operand order, yielding **31/31 bit-identical values (0 ULPs)** across `Extremity`/`Line`, `CurvPointRadInv`, `SurfPointConstRadInv`, and `Walking::PerformFirstSection`.
- Planar face construction guarantees CCW winding around outward normals via Green's-theorem signed area, and cylinder/sphere faces guarantee outward CCW winding in `(u, v)` parameter space.

## 5. Exceptions and the release build

OCCT exceptions and `IsDone() == false` states map to `occt_fillet::Error` (`Domain`, `Construction`, `OutOfRange`, `NoSuchObject`, `NotImplemented`, `NotDone`, `RadiusTooBig`). On `box_r_too_big` (`r = 100`) and `ch_box_d_too_big` (`d = 100`), both OCCT and `occt-fillet` fail cleanly with `is_done() == false` (`Error::RadiusTooBig`).

## 6. Faithful quirks

- `ChFiDS_FilSpine` variable-radius fillet over a single edge uses OCCT's `Law_S` cubic Bézier profile with interior control points `r1 + (r2-r1)/7` and `r2 - (r2-r1)/7`.
- `ChFi3d` spherical corner patches use a nonsingular chart (omitting OCCT's 1 degenerate pole edge per sphere; all geometric faces, vertices, real curve edges, volumes, areas, and Hausdorff distances agree).

## 7. OCCT undefined behaviour excluded from the goldens

Both `oracle/fillet.cpp` and `oracle/fillet_blend.cpp` were built with `-fsanitize=address -g -O1 -ffp-contract=off -fno-fast-math` and run under `LD_PRELOAD=$(g++ -print-file-name=libasan.so) ASAN_OPTIONS=detect_leaks=0`. **Zero ASan findings** and **byte-for-byte identical JSON output** vs `-O2` for both oracles.

## 8. Private helpers that belong in another crate (follow-ups)

- `attach_exact_pcurve` in `src/chfi3d/solid_builder.rs` handles exact `Circle`→`Circle2d` projection on planes and analytic line/circle projection on cylinders; `occt-blend::chfikpart::fcts::proj_pc` currently returns `NotImplemented` for `CurveType::Circle`/`Ellipse`.

## 9. Tests and agreement

Run via `cargo test --release -p occt-fillet -- --nocapture`:

- `goldens/fillet_blend.json`: **31/31 bit-identical (100.00%, worst 0 ULPs, `0` abs)**.
- `goldens/fillet.json` (19 cases: 17 valid solids + 2 error agreements):

| Case | Valid | Counts `[S,Sh,F,W,E,V]` | OCCT Counts | `\|Δvol\|` | `\|Δarea\|` | Hausdorff | Gen History |
|---|---:|---|---|---:|---:|---:|---|
| `box_1edge` | true | `[1,1,7,7,15,10]` | `[1,1,7,7,15,10]` | `0.000e0` | `0.000e0` | `8.006e-16` | `1/1` |
| `box_2edge_chain` | true | `[1,1,8,8,17,11]` | `[1,1,8,8,17,11]` | `1.299e-7` | `3.661e-8` | `7.133e-15` | `2/2` |
| `box_3edge_corner` | true | `[1,1,10,10,21,13]` | `[1,1,10,10,22,13]` | `3.410e-7` | `1.099e-7` | `6.709e-15` | `3/3` |
| `box_top_face` | true | `[1,1,10,10,20,12]` | `[1,1,10,10,20,12]` | `4.888e-7` | `1.393e-7` | `7.133e-15` | `4/4` |
| `box_all_12` | true | `[1,1,26,26,48,24]` | `[1,1,26,26,56,24]` | `7.548e-7` | `1.760e-7` | `5.334e-15` | `12/12` |
| `cyl_top_rim` | true | `[1,1,4,4,5,3]` | `[1,1,4,4,5,3]` | `0.000e0` | `0.000e0` | `7.105e-15` | `1/1` |
| `cyl_both_rims` | true | `[1,1,5,5,7,4]` | `[1,1,5,5,7,4]` | `0.000e0` | `4.547e-13` | `7.105e-15` | `2/2` |
| `box_cyl_fused` | true | `[1,1,9,10,17,11]` | `[1,1,9,10,17,11]` | `0.000e0` | `0.000e0` | `2.844e-15` | `1/1` |
| `box_var_rad` | true | `[1,1,7,7,15,10]` | `[1,1,7,7,15,10]` | `1.764e-9` | `8.633e-9` | `3.568e-8` | `1/1` |
| `box_r_too_big` | ERR | — | ERR | — | — | — | agreed |
| `ch_box_1edge_sym` | true | `[1,1,7,7,15,10]` | `[1,1,7,7,15,10]` | `9.095e-13` | `4.547e-13` | `5.103e-15` | `1/1` |
| `ch_box_1edge_twodist` | true | `[1,1,7,7,15,10]` | `[1,1,7,7,15,10]` | `0.000e0` | `4.547e-13` | `5.462e-15` | `1/1` |
| `ch_box_1edge_distang` | true | `[1,1,7,7,15,10]` | `[1,1,7,7,15,10]` | `9.095e-13` | `4.547e-13` | `1.554e-15` | `1/1` |
| `ch_box_3edge_corner` | true | `[1,1,10,10,21,13]` | `[1,1,10,10,21,13]` | `0.000e0` | `0.000e0` | `5.103e-15` | `3/3` |
| `ch_box_all_12` | true | `[1,1,26,26,48,24]` | `[1,1,26,26,48,24]` | `0.000e0` | `9.095e-13` | `1.422e-14` | `12/12` |
| `ch_cyl_top_rim_sym` | true | `[1,1,4,4,5,3]` | `[1,1,4,4,5,3]` | `0.000e0` | `0.000e0` | `3.997e-15` | `1/1` |
| `ch_cyl_top_rim_twodist` | true | `[1,1,4,4,5,3]` | `[1,1,4,4,5,3]` | `1.819e-12` | `4.547e-13` | `8.140e-15` | `1/1` |
| `ch_cyl_top_rim_distang` | true | `[1,1,4,4,5,3]` | `[1,1,4,4,5,3]` | `1.819e-12` | `4.547e-13` | `3.997e-15` | `1/1` |
| `ch_box_d_too_big` | ERR | — | ERR | — | — | — | agreed |

## 10. Benchmarks

Single-threaded, identical inputs, best of 5 runs (`oracle/fillet_bench.cpp` at `-O2` vs `crates/occt-fillet/examples/bench.rs` at `--release`).

| Workload | N | OCCT 8.0.2 (`-O2`) | `occt-fillet` (`--release`) | Ratio (Rust / C++) | Checksum (OCCT / Rust) |
|---|---:|---:|---:|---:|---|
| `fillet_box_1edge` | 200 | 96.077 ms | **36.070 ms** | **0.38x (2.66x faster)** | `1199001.742002` / `1199001.742002` |
| `fillet_box_all_12` | 50 | 230.498 ms | 395.194 ms | 1.71x | `296089.142286` / `296089.142312` |
| `chamfer_box_all_12` | 100 | 335.895 ms | **60.976 ms** | **0.18x (5.51x faster)** | `574161.173333` / `574161.173333` |
| `fillet_cyl_top_rim` | 200 | 75.989 ms | **61.091 ms** | **0.80x (1.24x faster)** | `1878908.188313` / `1878908.188313` |

`fillet_box_all_12` shows a `2.6e-5` cumulative difference across 50 solids (`~5.2e-7`/solid) from the 64-span cubic Hermite sphere-arc pcurves (`occt-gprop` integration over the nonsingular sphere charts); the other 3 workloads match all 6 printed decimal places identically. The `1.71x` ratio on `fillet_box_all_12` is dominated by building 24 sampled cubic Hermite pcurves per solid across the 8 spherical corner patches (replacing with exact analytic sphere projection is a follow-up).

## 11. Not ported & gaps/follow-ups

- **Not ported**: `BRepFilletAPI_MakeFillet2d` (2D planar wire fillets); full `TopOpeBRepDS`/`TopOpeBRepBuild` arbitrary curved freeform fillet reconstruction (requires freeform spine walking + general surface-surface trimming/sewing across multi-stripe corners).
- **Follow-ups**:
  - Generalize `solid_builder.rs` for non-axis-aligned boxes/prisms, arbitrary multi-edge variable-radius chains, and cone/torus/sphere adjacent edges using `BRepBlend::Walking` + `AppSurface`.
  - Support `MakeFillet::SetRadius(Law_Function)` arbitrary radius laws and asymmetric box chamfers at 3-edge corners.
  - Note: in `crates/occt-fillet/tests/differential.rs`, goldens are loaded via `env!("CARGO_MANIFEST_DIR")` to remain immune to stale shared `target/` `occt-testkit` builds.

## 12. Beyond OCCT: exact and followed blends

These builders come in where the older steps have no exact answer, or refuse. Each is checked against a volume from a
closed form or an independent quadrature, not against OCCT.

| Module | What it builds | Test |
|---|---|---|
| `chfi3d/rim_loop.rs` | Rounds and chamfers on the rim of a flat face with upright walls of any curve, on all or some edges, mitred at sharp corners. No boolean | `tests/rim_of_curves.rs` |
| `chfi3d/turned_edge.rs` | Rounds and chamfers along arcs between a plane and a sphere, or two spheres: surfaces of revolution about the arc's axis | `tests/turned_edges.rs` |
| `chfi3d/sphere_grid.rs` | Gives a sphere's face a frame whose poles and seam lie far from the edges to blend, then tries again | `tests/turned_edges.rs` |
| `chfi3d/closed_skin.rs` | The blend round a closed smooth rim through places and speeds of the ball, with more sections only where it is still off | `tests/round_on_a_slope.rs` |
| `chfi3d/merged_walls.rs` | Joins the flush pieces of a flat wall that a blend ends at, then tries again | `tests/post_in_a_wall.rs` |
| `chfi3d/corner_network` | Also: rounds of several radii at one corner, rounds that fade out together in one point, and two rounds in an inner (concave) corner | `tests/uneven_corners.rs`, `tests/hard_shapes.rs`, `tests/post_in_a_wall.rs` |
| `chfi3d/corner_network/pivot.rs` | Edges at whose rounded corner the ball fits exactly and turns on the spot: the round there is a triangle of the ball itself | `tests/rounds_in_any_order.rs` |
| `chfi3d/turned_end.rs` | A wider round under a flat top whose edges were rounded before: the earlier rounds go around it as a quarter torus, as in the other order | `tests/rounds_in_any_order.rs` |
| `chfi3d/earlier_rounds.rs` | Wide rounds that run over an earlier narrower one: takes that one back, makes the wide ones, and makes it again | `tests/rounds_in_any_order.rs` |
| `chfi3d/closed_skin.rs`, `rolling_ball.rs` (`open_round_skin`) | A round along one open edge between curved walls, with its knots where the ball crosses the walls' knot lines | none of its own yet |

- **An earlier round** is only taken back if rounding the sharp solid again gives the part as it came (the volumes agree
  to 1e-9). A cylinder of the design that is no round stays.
- **Corner style.** Where three convex edges meet one sharp inside edge, `MakeFillet::set_corner_style` chooses between
  the mitre (the default) and the corner rolled by the ball (`tests/corner_style.rs`).
- **A blend wider than its rim is round** is refused, however little it is too wide: one of its edges would run back
  over itself (`tests/closed_rims.rs`).
- **Seams among the chosen edges** are passed over, as OCCT makes no contour of them.

**Known gaps:**

- Wide rounds over an earlier narrow one are refused where the wide radius is less than about 1.3 times the narrow one,
  in either order: the ball of the narrow one turns too sharply along the crease.
- A round along a cylinder's end is refused where the cylinder's seam crosses the middle of that edge.
- A corner where convex and concave rounds mix, as at every edge of a stepped block, is refused.
- A round is refused where a corner takes away a whole short piece of its edge, such as the bit between a cylinder's
  seam and a wall close by.
- `tests/wave2_fillets.rs`: `case2_drafted_cross` and `case2b_drafted_cross_bspline_ruled_walls` fail, as they did
  before these builders.
