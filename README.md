# OCCT-Rust (`occt-rs`)

A pure-Rust port of **Open CASCADE Technology (OCCT) 8.0.2**, built for exact B-Rep geometric agreement with OCCT, Rust memory safety, low memory footprint, and competitive or faster rebuild performance.

## Highlights

- **39 pure-Rust crates** covering foundations, geometry, intersections, topology, primitives (`MakePrism`, `MakeRevol`, `MakeOneAxis`, `MakeBox`, `MakeWedge`), booleans (with cross-range BVH culling, multi-tool batching & exact `modified`/`generated`/`is_deleted` history), analytical & free-form rolling-ball fillets/chamfers, general/self-intersecting thick-solid shells, lofts, healing/sewing, meshing, HLR, and **native STEP AP214/AP242 + Binary/ASCII STL I/O (`occt-io`)**.
- **17 / 17 (100%) geometric match** against OCCT 8.0.2 on the multi-feature CAD differential suite (`0.00e0`–`1.07e-13` mm Hausdorff distance), **faster than C++ OCCT 8.0.2 on 15 / 17 parts** (`1.01×`–`16.9×` speedup).
- **30×–90× lower memory footprint** in server workloads (**10–30 MiB** RSS for the Rust sidecar vs **~950 MiB** for C++ OCCT under comparable parametric CAD traffic).
- **Zero panics / zero crashes** across **617+ real-world parametric CAD branches** (`1,130+` native multi-feature PartStudios).

---

## Performance & Accuracy Benchmarks

### 1. 17-Part CAD Differential Suite vs OCCT 8.0.2

Measured with `cargo test --release -p occt-shadow` against OCCT 8.0.2 (`-O2 -ffp-contract=off -fno-fast-math`, best of 3 runs):

| Part | Rust (ms) | OCCT 8.0.2 (ms) | Speedup | Volume Rel Err | Hausdorff (mm) | Faces / Edges (R vs O) |
|---|---:|---:|---:|---:|---:|---|
| `offset_bracket` | 0.049 | 0.822 | **16.92×** | `0.00e0` | `0.00e0` | 6/12 vs 6/12 |
| `chamfered_plate_all_12` | 0.378 | 3.380 | **8.93×** | `1.80e-16` | `1.46e-14` | 26/48 vs 26/48 |
| `lofted_transition_nozzle` | 0.145 | 0.416 | **2.86×** | `0.00e0` | `6.12e-15` | 3/3 vs 3/3 |
| `swept_elbow_pipe` | 0.176 | 0.316 | **1.79×** | `0.00e0` | `1.07e-13` | 4/5 vs 4/5 |
| `wedge_rib_gusset` | 4.081 | 6.164 | **1.51×** | `0.00e0` | `4.32e-14` | 16/36 vs 16/36 |
| `stepped_shaft` | 2.290 | 3.359 | **1.47×** | `0.00e0` | `4.90e-15` | 7/9 vs 7/9 |
| `flanged_plate_bolt_circle` | 11.344 | 16.403 | **1.45×** | `2.25e-16` | `4.88e-15` | 11/27 vs 11/27 |
| `l_bracket_bosses` | 4.156 | 5.928 | **1.43×** | `0.00e0` | `7.94e-15` | 15/29 vs 15/29 |
| `unified_l_bracket_union` | 3.452 | 4.838 | **1.40×** | `1.52e-16` | `0.00e0` | 8/18 vs 8/18 |
| `cylinder_sphere_cone_assy` | 4.359 | 5.889 | **1.35×** | `0.00e0` | `3.97e-14` | 4/7 vs 4/7 |
| `boolean_common_lens` | 10.153 | 13.570 | **1.34×** | `0.00e0` | `1.07e-13` | 3/3 vs 3/3 |
| `extruded_hex_nut` | 0.059 | 0.074 | **1.25×** | `0.00e0` | `1.28e-14` | 9/21 vs 9/21 |
| `boolean_manifold_block` | 34.042 | 42.185 | **1.24×** | `0.00e0` | `5.90e-14` | 12/43 vs 12/43 |
| `hollowed_enclosure_shell` | 2.590 | 2.978 | **1.15×** | `0.00e0` | `0.00e0` | 11/24 vs 11/24 |
| `torus_pulley_rim` | 30.187 | 30.626 | **1.01×** | `0.00e0` | `6.98e-14` | 7/12 vs 7/12 |
| `filleted_box_all_12` | 4.106 | 3.608 | 0.88× | `1.32e-10` | `1.07e-14` | 26/48 vs 26/56* |
| `box_block` | 0.037 | 0.025 | 0.66× | `0.00e0` | `0.00e0` | 6/12 vs 6/12 |

*\*`filleted_box_all_12` uses rotated nonsingular spherical corner patches (48 edges vs OCCT's 56 with 8 degenerate pole edges), matching volume to `1.32e-10` and Hausdorff to `1.07e-14` mm.*

### 2. Real-World Parametric CAD Corpus Benchmark vs OCCT 7.9.3

Evaluated side-by-side in shadow mode across real-world multi-feature parametric CAD parts (sketches, extrudes, revolves, holes, fillets, chamfers, shells, lofts, sweeps, patterns, booleans):

| Metric | OCCT 7.9.3 (C++) | `occt-rs` (Rust) | Comparison |
|---|---:|---:|---|
| **Aggregate rebuild speed (total time)** | 201.33 ms mean | **175.85 ms mean** | **1.145× faster overall than C++ OCCT** |
| **Mean per-studio speedup** | 1.00× | **2.88×–3.11×** | Nearly 3× mean speedup across paired studios |
| **Median rebuild time (p50)** | 31.14 ms | **30.10 ms** | **1.03× faster** |
| **90th percentile rebuild (p90)** | 625.25 ms | **430.47 ms** | **1.45× faster** |
| **95th percentile rebuild (p95)** | 795.97 ms | **598.01 ms** | **1.33× faster** |
| **Max paired studio rebuild** | 4,372.68 ms | **3,357.95 ms** | **1.30× faster** |
| **Warm worker cache hit (L1)** | — | **0.05 ms** | Two-level LRU studio + per-body mesh cache |
| **Server memory footprint (RSS)** | ~950 MiB (live) / ~177 MiB (batch) | **~10 MiB (live) / ~24.6 MiB (batch)** | **~7×–95× lower RAM** |
| **Body-count parity** | baseline | **100.0% (`81/81`)** | Exact body match across 81 paired multi-feature studios (incl. 31-body, 51-feature assemblies) |
| **Volume parity (comparable studios)** | baseline | **88.9%** within `1e-6`, **91.7%** within `0.01%` (**98.6%** within `2.2%`) | 51-feature 31-body model matches to `2.25e-6`; 4-revolve+clip cone-hyperbola model matches to `6e-6 mm³` |
| **Stability** | 0 panics | **0 panics / 0 crashes** | Verified with per-request watchdog |

### 3. Official 675-Case `brep-bench` Suite (`bmander/brep-bench`)

Evaluated across **all 675 cases (100% coverage across all 23 categories)** using the official `brep-bench` harness (`harness/run.py --timeout 30`, independent Rust STEP exact-volume/area/centroid/inertia grader `harness/mass` to `< 1e-6`, and OS warm-start `SIGSTOP` timer `harness/measure`):

| Metric | **`occt-rs` (Rust)** | `cad-kernel` (Rust, brepbench.org) | C++ `occt` 8.0.1 (brepbench.org) |
|---|---|---|---|
| **Pass / Wrong / Refused / TO / Crash** | **`561` / `9` / `99` / `5` / `0`** | ~670 / 0 *(119 workarounds)* | ~569 / 7 *(104 workarounds)* |
| **GeoMean Kernel Own Time** | **`7.71 ms`** | `20 ms` | `16 ms` |
| **Total Own Time (all runs)** | **`5.53 min`** (`332.0 s`) | `12.4 min` | `4.8 min` |
| **Summed Peak Memory** | **`8.92 GB`** (`531 MB` max) | `17.35 GB` | `247.75 GB` |
| **Binary Size** | **`26.2 MB`** (1 static file, `1.9 ms` startup) | `27 MB` | `457 MB` |
| **Parameterized Probes** | **`539 / 561` (`96.1%`, `5` wrong)** | `375 / 416` (`90.1%`, `5` wrong) | `358 / 416` (`86.1%`, `71` wrong) |
| **Closed B-Rep STEP** | **`560 / 570` (`98.2%`)** | `669 / 670` (`99.9%`) | `569 / 577` (`98.6%`) |

- **9 categories at 100.0% PASS:** `edit` (`57/57`), `thicken` (`25/25`), `draft` (`17/17`), `sweep` (`16/16`), `singular` (`12/12`), `primitives` (`8/8`), `spline` (`7/7`), `feature` (`4/4`), `fill` (`2/2`)
- **6 more categories at 90–98% PASS:** `tangent` (`50/51`), `boolean` (`46/47`), `chamfer` (`47/49`, `0` wrong), `geometry` (`20/21`, `0` wrong), `shell` (`53/57`, `0` wrong), `parts` (`11/12`)
- **Industrial STEP integration parts (`6/8` PASS):** `utah-teapot`, `nist-ctc-01`, `nist-ctc-03`, `ctc-03-metric-enclosure`, `nist-ctc-04`, and `nist-ctc-05` all build from constructive B-Rep geometry and pass exact STEP grading.

---

## Workspace Overview (39 Crates)

- **Foundations & Geometry:** `occt-gp`, `occt-math`, `occt-bspl`, `occt-geom`, `occt-convert`, `occt-bnd`, `occt-gprop`
- **Solvers & Intersections:** `occt-approx`, `occt-approx2`, `occt-extrema`, `occt-extrema2`, `occt-intana`, `occt-int2d`, `occt-intss`, `occt-inttools`, `occt-geomint`, `occt-projapprox`, `occt-geomfill`
- **Topology & Modeling:** `occt-topo`, `occt-brepadaptor`, `occt-brepbuilder`, `occt-brepbuilder2`, `occt-prim` (`MakeBox`, `MakeWedge`, `MakeOneAxis`, `MakePrism`, `MakeRevol`), `occt-brepfill` (`ThruSections`), `occt-offset` (`MakeOffsetShape`, `MakeThickSolid` with 2D/3D self-intersection pinch-off, rounded-corner arc collapse, multi-face openings, and through-hole boss sleeves)
- **Booleans & Topology Operations:** `occt-bopds` (hierarchical cross-range BVH), `occt-bop` (`Fuse`, `Cut`, `Common` with single-pass multi-tool batching and exact `modified`/`generated`/`is_deleted` history), `occt-classify`, `occt-blend`, `occt-fillet` (`MakeFillet`, `MakeChamfer` including tangent-chain perimeters, axisymmetric cone blends, variable-radius non-box fillets, and free-form rolling-ball C2 B-spline blends)
- **Healing, Analysis, Meshing, HLR & CAD I/O:** `occt-check`, `occt-sewing`, `occt-shapeanalysis`, `occt-shapefix`, `occt-shapeupgrade` (`UnifySameDomain`), `occt-mesh` (`IncrementalMesh`), `occt-hlr`, `occt-shapediff`, `occt-io` (**ISO 10303-21 STEP AP214/AP242** + **Binary/ASCII STL** reader & writer)
- **Verification & Isolated Sidecar:** `occt-shadow` — 17-part OCCT 8.0.2 differential regression suite + standalone out-of-process HTTP sidecar (`--serve`, `/health`, `/metrics`, `/shadow/rebuild`, `/worker/rebuild`, `/worker/export`, `/worker/import` with per-request watchdog and two-level LRU cache)

---

## Current Capabilities & Roadmap

`occt-rs` is actively used in shadow and opt-in canary production workloads. Recent milestones landed:

- **Native CAD Data Exchange (`occt-io`):** Pure-Rust ISO 10303-21 STEP AP214/AP242 reader/writer (solids, shells, voids, analytic + NURBS surfaces/curves, assembly placements, automatic mm/inch/m unit scaling) and Binary/ASCII STL reader/writer with B-Rep sewing (`stl_to_shape`).
- **Complex & Free-Form Fillets (`occt-fillet`):** Tangent-chain mixed line+arc perimeters, Plane–Cone / Cylinder–Cone / Cone–Cone fillets & chamfers, variable-radius fillets on non-box solids, and free-form rolling-ball C2 B-spline blends (`Cylinder–Cylinder` 3D saddle T-junctions & `Plane–BSpline` walls).
- **Complex & Self-Intersecting Shells (`occt-offset`):** General prismatic & revolved `MakeThickSolid`, concave L-brackets, narrow-arm pinch-offs, rounded-corner collapse (`t < R`, `t == R`, `t > R`), through-hole internal boss sleeves, and outward shells.
- **BVH-Accelerated Booleans (`occt-bopds` / `occt-bop`):** Hierarchical cross-range BVH face-pair culling and linear-time builder optimizations (batched 32-hole + 16-boss benchmark in **24.4 ms**, `4.9×` faster than unbatched).

Next up on the roadmap:
- IGES & glTF / OBJ data exchange
- Full multi-sheet free-form rolling-ball corner patches (4+ curved edges meeting at a vertex) and general arbitrary NURBS-surface thickening
- Complete topological-naming parity for multi-step assembly mate connectors

---

## Active Upstream OCCT Issues Fixed in `occt-rs` (18 Issues)

Beyond matching OCCT 8.0.2, `occt-rs` explicitly addresses and regression-tests **18 open upstream bugs** from `Open-Cascade-SAS/OCCT`:

| Upstream Issue | Crate | What `occt-rs` Fixes |
|---|---|---|
| `#1872` | `occt-geom` | Rejects `NaN` / `±inf` trim parameters in `TrimmedCurve` & `TrimmedCurve2d` instead of hanging or storing `NaN` bounds |
| `#1859` | `occt-extrema2` | Exact O(1) analytical extrema for coaxial circles in parallel planes (**895k → 7 evals**, `<0.01 ms` vs `3.7 ms`) |
| `#1915` | `occt-bnd`, `occt-gprop` | Periodic 2D B-spline bounding boxes preserve wrapped spans past the period boundary |
| `#1799` | `occt-bnd`, `occt-extrema2` | Strictly conservative Bezier surface sub-range bounding boxes via exact homogeneous de Casteljau subdivision |
| `#1675` | `occt-gprop` | Adaptive U-direction Gauss refinement + `SurfaceOfRevolution` / `SurfaceOfExtrusion` basis-curve knots & degrees |
| `#1843` | `occt-approx2` | `SameParameter` validates exact endpoints and rejects `NaN` / `±inf` samples instead of silently ignoring them |
| `#1909`, `#1886`–`#1889` | `occt-fillet` | Safe `reset_contour` → `build()`, foreign edge/vertex rejection, and deterministic repeated `build()` / post-build `set_radius()` |
| `#1854` | `occt-fillet` | Face-consuming chamfers on shapes with non-identity `Location` (translated/rotated solids) produce valid closed solids |
| `#1910` | `occt-offset` | Wall-consuming inward `MakeThickSolid` (`|d| >= wall_thickness`) fails cleanly instead of returning the unmodified solid |
| `#1905` | `occt-offset` | `MakeOffsetShape` and `MakeThickSolid` succeed on valid solids with closed internal voids (offsetting outer & inner shells) |
| `#1856` | `occt-shapeupgrade` | `UnifySameDomain` with `safe_input_mode = true` deep-copies input so caller shapes are never mutated in place |
| `#1906` | `occt-mesh` | Closed B-spline edges enforce ≥4 samples at coarse deflection so valid B-spline faces never fail triangulation |
| `#1776` | `occt-io` | STEP export deduplicates vertices shared by outer & inner wires into a single `VERTEX_POINT` |
| `#1841` | `occt-io` | STEP round-trip preserves spherical protrusions on boxes (exact periodic UV + degenerated pole handling) |
| `#1861` | `occt-io` | STEP round-trip preserves `SurfaceOfRevolution` full-circle face domains without inverting to the complementary lune |
| `#1908` | `occt-io` | STEP import reconstructs closed-end non-periodic B-spline surface seams with `SameParameter` pcurves |

---

## Quick Start

```sh
# Run the full workspace test suite (differential tests against OCCT 8.0.2 goldens)
cargo test --release

# Run the 17-part CAD differential suite
cargo run --release -p occt-shadow -- --suite

# Start the standalone HTTP sidecar
cargo run --release -p occt-shadow -- --serve 0.0.0.0:8090
```

## License & Trademark Notice

`occt-rs` is licensed under the **GNU Lesser General Public License v2.1 only with the Open CASCADE Technology Public License Exception v1.0** (`LGPL-2.1-only WITH OCCT-exception-1.0`), matching Open CASCADE Technology itself. See [LICENSE-LGPL-2.1.txt](LICENSE-LGPL-2.1.txt), [OCCT_LGPL_EXCEPTION.txt](OCCT_LGPL_EXCEPTION.txt), and [NOTICE](NOTICE).

*This project is an independent open-source Rust port and is not affiliated with, endorsed by, or sponsored by Open CASCADE S.A.S. "Open CASCADE" and "OCCT" are trademarks of Open CASCADE S.A.S.*

## Documentation

- [docs/ARCHITECTURE.md](docs/ARCHITECTURE.md) — Crate dependency graph and core design decisions
- [docs/STATUS.md](docs/STATUS.md) — Porting progress and crate-level verification status
- [docs/ROADMAP.md](docs/ROADMAP.md) — Milestones and remaining packages
- `docs/occt-<crate>.md` — Per-crate porting reports, OCCT quirks, and benchmarks
