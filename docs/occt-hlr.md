# occt-hlr

Port of OCCT 8.0.2 `ModelingAlgorithms/TKHLR` (`HLRAlgo`, `Intrv`, `Contap`, and `HLRBRep`) to Rust.
Headline differential results against OCCT 8.0.2 (ASan-verified, `-O2` byte-for-byte match, 0 ASan findings):
- `hlr_algo` (`HLRAlgo_Projector`, `HLRAlgo` MinMax encode/decode/update, `Intrv_Intervals`, `HLRAlgo_EdgeStatus`/`EdgeIterator`): **753/753 (100.00%) bit-identical, worst 0 ULPs**.
- `hlr_contap` (`Contap_ContAna`): **86/86 (100.00%) bit-identical, worst 0 ULPs**; (`Contap_Contour`): **20/20 (100%) exact line-count matches** across cylinders, cones, spheres, and tori in front, top, iso, oblique, and perspective views.
- `hlr_poly` (`HLRBRep_PolyAlgo` + `HLRBRep_PolyHLRToShape` on OCCT triangulations): **13/35 exact bucket-count matches** (all 5/5 box views, all 5/5 prism views, plus cylinder/cone/compound top views), with Hausdorff **0.000e0–2.512e-15**; end-to-end `occt-mesh` box iso matches `(v=9, h=3)`.
- `hlr_exact` (`HLRBRep_Algo` + `HLRBRep_HLRToShape`): **box 5/5 views at 0.000e0–8.379e-15 Hausdorff**; **prism 4/5 views at 0.000e0–3.972e-15 Hausdorff** (`front`, `top`, `iso`, `persp_iso`); `out_v` counts match on all 5 `front` views (`cylinder=2, cone=2, sphere=2, torus=7, compound=2`).
- Single-threaded benchmarks (best of 5, matching checksums): `project_xyz` **1.35× faster**, `contana_sphere` **0.83×**, `edge_status_hide` **3.43× faster**, `poly_hlr_box_iso` **1.73× faster**.

## 2. Design notes

- **Module layout**:
  - `occt_hlr::hlralgo`: `HLRAlgo`, `Intrv`, projection, bit-packed MinMax boxes, blocks, interference types, `EdgeStatus`/`EdgeIterator`, polygonal hiding data structures, and `PolyAlgo`.
  - `occt_hlr::contap`: analytic (`ContAna`) and general (`Contour` with `IWalking`, `Search`, `SearchInside`, `SurfFunction`, `ArcFunction`, `SurfProps`, `HContTool`) contour/silhouette extraction.
  - `occt_hlr::hlrbrep`: `HlrCurve`, `HlrSurface`, `EdgeData`/`FaceData`/`FaceIterator`, `EdgeBuilder`/`EdgeIList`/`EdgeInterferenceTool`, `ShapeToHLR`/`HlrData`/`Hider`/`InternalAlgo`/`HlrAlgo`/`HlrToShape`, and `HlrPolyAlgo`/`PolyHlrToShape`.
- **Triangulation decoupling**: `occt-topo` does not store `Poly_Triangulation` directly on `TFace`; `occt-mesh::IncrementalMesh::result()` returns a `MeshResult` out-of-band. `HlrPolyAlgo` therefore exposes three loaders:
  - `load(shape)` — meshes via `occt-mesh::IncrementalMesh`.
  - `load_with_mesh(shape, mesh)` — reuses a precomputed `MeshResult`.
  - `load_raw(RawPolyShape)` — accepts raw face triangulations, optional per-node normals, and edge polylines (used for decoupled differential verification against OCCT triangulations).
- **Shape deduplication**: `ShapeToHLR::load` keys faces, edges, and vertices by `SameShapeKey` (`is_same` + `hash_code`, matching OCCT `TopTools_ShapeMapHasher` = `(TShape, Location)`). Using raw `tshape_addr()` alone dropped translated shared faces/edges such as the top face and 6 top edges of `MakePrism`.
- **Reused workspace crates**: `occt-gp`, `occt-math`, `occt-bspl`, `occt-geom`, `occt-topo`, `occt-bnd`, `occt-extrema`, `occt-extrema2`, `occt-brepadaptor`, `occt-brepbuilder`, `occt-brepbuilder2`, `occt-classify`, `occt-int2d`, `occt-intana`, `occt-intss`, `occt-mesh` (dev-deps: `occt-prim`, `occt-shapediff`, `occt-testkit`, `serde_json`).
- **Normal fallback**: When `RawFacePoly::normals` is empty on a non-planar face, `HlrPolyAlgo` computes area/angle-weighted vertex normals via `average_normal` so silhouette outlines are still generated without explicit UV normals.
- **2D edge-curve intersection**: `Hider::hide` uses direct 2D line-line intersection for projected planar boundary segments instead of pulling in `IntConicConic` (which currently exposes conic pairs without generic line-line dispatch).

## 3. Ported files

| OCCT 8.0.2 (`TKHLR`) | Rust module |
| --- | --- |
| `Intrv/Intrv_Interval.{hxx,lxx,cxx}`, `Intrv_Intervals.{hxx,cxx}` | `src/hlralgo/intrv.rs` |
| `HLRAlgo/HLRAlgo_Projector.{hxx,lxx,cxx}` | `src/hlralgo/projector.rs` |
| `HLRAlgo/HLRAlgo.{hxx,cxx}` | `src/hlralgo/minmax.rs` |
| `HLRAlgo/HLRAlgo_EdgesBlock.{hxx,lxx,cxx}`, `WiresBlock.{hxx,lxx,cxx}` | `src/hlralgo/blocks.rs` |
| `HLRAlgo/HLRAlgo_EdgeStatus.{hxx,lxx,cxx}`, `EdgeIterator.{hxx,lxx,cxx}` | `src/hlralgo/edge_status.rs` |
| `HLRAlgo/HLRAlgo_Intersection.{hxx,lxx}`, `Coincidence.{hxx,lxx}`, `Interference.{hxx,lxx}` | `src/hlralgo/interference.rs` |
| `HLRAlgo/HLRAlgo_PolyMask.hxx`, `TriangleData.hxx`, `PolyHidingData.hxx`, `BiPoint.{hxx,lxx,cxx}`, `PolyData.{hxx,cxx}`, `PolyShellData.{hxx,cxx}` | `src/hlralgo/poly_data.rs` |
| `HLRAlgo/HLRAlgo_PolyInternalNode.hxx`, `PolyInternalSegment.hxx`, `PolyInternalData.{hxx,cxx}` | `src/hlralgo/poly_internal.rs` |
| `HLRAlgo/HLRAlgo_PolyAlgo.{hxx,cxx}` | `src/hlralgo/poly_algo.rs` |
| `Contap/Contap_IType.hxx`, `Contap_TFunction.hxx`, `Contap_Point.{hxx,lxx}`, `Contap_Line.{hxx,lxx}` | `src/contap/types.rs` |
| `Contap/Contap_ContAna.{hxx,cxx}` | `src/contap/cont_ana.rs` |
| `Contap/Contap_SurfProps.{hxx,cxx}` | `src/contap/surf_props.rs` |
| `Contap/Contap_HContTool.{hxx,cxx}`, `Contap_HCurve2dTool.{hxx,lxx,cxx}` | `src/contap/hcont_tool.rs` |
| `Contap/Contap_SurfFunction.{hxx,lxx,cxx}` | `src/contap/surf_function.rs` |
| `Contap/Contap_ArcFunction.{hxx,lxx,cxx}` | `src/contap/arc_function.rs` |
| `Contap/Contap_TheSearch.{hxx,cxx}`, `Contap_TheSearchInside.{hxx,cxx}` | `src/contap/search.rs` |
| `Contap/Contap_Contour.{hxx,lxx,cxx}` | `src/contap/contour.rs` |
| `HLRBRep/HLRBRep_TypeOfResultingEdge.hxx`, shared 2D result structs | `src/hlrbrep/types.rs` |
| `HLRBRep/HLRBRep_Curve.{hxx,lxx,cxx}` | `src/hlrbrep/curve.rs` |
| `HLRBRep/HLRBRep_Surface.{hxx,lxx,cxx}` | `src/hlrbrep/surface.rs` |
| `HLRBRep/HLRBRep_EdgeData.{hxx,lxx,cxx}`, `FaceData.{hxx,lxx,cxx}`, `FaceIterator.{hxx,lxx,cxx}` | `src/hlrbrep/edge_data.rs` |
| `HLRBRep/HLRBRep_EdgeBuilder.{hxx,cxx}`, `EdgeIList.{hxx,cxx}`, `EdgeInterferenceTool.{hxx,lxx,cxx}` | `src/hlrbrep/edge_builder.rs` |
| `HLRBRep/HLRBRep_PolyAlgo.{hxx,cxx}`, `PolyHLRToShape.{hxx,lxx,cxx}` | `src/hlrbrep/poly_algo.rs` |
| `HLRBRep/HLRBRep.{hxx,cxx}`, `Data.{hxx,lxx,cxx}`, `Hider.{hxx,cxx}`, `InternalAlgo.{hxx,cxx}`, `ShapeToHLR.{hxx,cxx}`, `Algo.{hxx,cxx}`, `HLRToShape.{hxx,lxx,cxx}` | `src/hlrbrep/algo.rs` |

## 4. How bit-identity is kept

- Oracle programs compiled with `-ffp-contract=off -fno-fast-math` against OCCT 8.0.2 (`~/.local/opt/occt-8.0.2`).
- `HLRAlgo_PolyAlgo` 32-bit two's complement bit-packed `(nx, ny, nz)` boxes use explicit `wrapping_sub`, `wrapping_add`, and `wrapping_shl` with the exact OCCT masks `0x80100200` and `0x80100000`.
- `HLRAlgo_Projector` preserves the exact evaluation order of `SetTransformation`, `SetDirection`, `Project`, and `Shoot`.
- `oracle/hlr_algo.cpp` evaluates `rng.uniform` into explicit locals before constructing `gp_Pnt` so C++ argument-evaluation order matches Rust left-to-right order.
- `Contap_Search::find_all_roots_on_arc` skips sample points inside already-identified null segments and tightens Newton root refinement to `eps_f.min(1.0e-12)` so roots on curved arcs converge cleanly before `put_points_on_line`'s squared-distance check (`TOL_PETIT = 1e-10`).

## 5. Exceptions and the release build

- `occt_hlr::Error` wraps errors from `occt-gp`, `occt-geom`, `occt-math`, `occt-brepadaptor`, `occt-brepbuilder`, `occt-intss`, plus `NotDone`, `DomainError`, `ConstructionError`, `NotImplemented`, and `OutOfRange`.
- `Error` derives `Clone, Debug` (not `PartialEq`, because `occt_brepbuilder::Error` does not implement `PartialEq`).
- Invalid handles, degenerate axes, or missing surface/curve geometry return `Err(...)` instead of panicking.

## 6. Faithful quirks

- `HLRAlgo_Projector::Project(P, Pout)` (`HLRAlgo_Projector.cxx:178-186`): `case 0` (standard axonometry) computes `X, Y` and **omits** `Pout.SetCoord(X, Y);`, leaving `Pout` untouched. Preserved in `Projector::project_2d_in_place`.
- `HLRAlgo_Projector::Project(P, X, Y, Z)` (`HLRAlgo_Projector.cxx:297-302`): the `default:` branch omits perspective divide (unreachable for valid `myType` in `-1..=3`); `project_xyz` handles `_` with the perspective divide matching OCCT's `case -1`.
- `HLRBRep_HLRToShape` in OCCT emits each sharp edge once per adjacent face and splits box edges at isoparametric midpoints (e.g. `(0,0)-(0,15)` and `(0,15)-(0,30)`), whereas `HlrToShape::collect` deduplicates unique edges via `used[ei]`, producing half the edge count on boxes/prisms with identical geometry (0.000e0–8.379e-15 point-to-segment Hausdorff).

## 7. OCCT undefined behaviour excluded from the goldens

All four oracle binaries (`oracle/hlr_algo.cpp`, `oracle/hlr_contap.cpp`, `oracle/hlr_exact.cpp`, `oracle/hlr_poly.cpp`) were compiled and run with `-fsanitize=address -g -O1 -ffp-contract=off -fno-fast-math` and `ASAN_OPTIONS=detect_leaks=0`:
- **0 ASan findings** across all 4 programs.
- **Byte-for-byte identical** stdout between ASan (`-O1`) and `-O2` for all 4 goldens.
- Note: `oracle/hlr_algo.cpp` originally hit a `-Waggressive-loop-optimizations` warning (looping `0..16` over `MinMaxIndices::Min[8]`); fixed to iterate `0..8` over both `Min[8]` and `Max[8]` before generating the golden.

## 8. Private helpers

- `SameShapeKey` in `src/hlrbrep/algo.rs` wraps `Shape` with `is_same`/`hash_code` (could be provided as a shared `occt_topo::ShapeSameKey` helper).
- `pt_to_seg_dist` / `seg_hausdorff` in `tests/hlr_exact.rs` and `tests/hlr_poly.rs` could move into `occt-testkit` if reused by downstream crates.
- Direct 2D line-line intersection in `Hider::hide` could be replaced once `occt-int2d` exposes a line-line `IntConicConic` entry point.

## 9. Tests and agreement

Run: `cargo test --release -p occt-hlr -- --nocapture` (all tests pass).

| Golden | Sub-check | Cases / values | Bit-identical / Exact | Worst ULPs / Hausdorff | Notes |
| --- | --- | --- | --- | --- | --- |
| `goldens/hlr_algo.json` | `projector` | 672 values (7 views × 6 pts) | 672/672 (100.00%) | 0 ULPs | Ortho, iso, oblique, persp, trsf |
| `goldens/hlr_algo.json` | `minmax` | 65 values | 65/65 (100.00%) | 0 ULPs | Init/Update/Enlarge/Encode/Decode/SizeBox |
| `goldens/hlr_algo.json` | `intrv` | 6 values | 6/6 (100.00%) | 0 ULPs | Subtract + Intersect |
| `goldens/hlr_algo.json` | `edge_status` | 10 values | 10/10 (100.00%) | 0 ULPs | Hide overlapping intervals + iterators |
| `goldens/hlr_contap.json` | `cont_ana` | 86 values | 86/86 (100.00%) | 0 ULPs | Sphere, cylinder, cone (ortho & persp) |
| `goldens/hlr_contap.json` | `contour` | 20 shape × view cases | 20/20 (100%) | exact counts | `Lin`, `Circle`, `Walking`, `Restriction` |
| `goldens/hlr_poly.json` | raw mesh box (5 views) | 5 cases | 5/5 exact buckets | 0.000e0–2.512e-15 | `front`, `top`, `iso`, `oblique`, `persp_iso` |
| `goldens/hlr_poly.json` | raw mesh prism (5 views) | 5 cases | 5/5 exact buckets | 0.000e0 | L-shaped concave prism |
| `goldens/hlr_poly.json` | raw mesh cyl/cone/comp `top` | 3 cases | 3/3 exact buckets | 1.110e-16–2.220e-16 | Exact top views |
| `goldens/hlr_poly.json` | raw mesh curved (22 views) | 22 cases | 0/22 exact buckets | 0.65–19.98 | See §11 (no UV surface re-projection, seam `poly1==poly2`) |
| `hlr_poly_end_to_end_occt_mesh` | `occt-mesh` box `iso` | 1 case | `v=9, h=3` exact | — | End-to-end meshing + poly HLR |
| `goldens/hlr_exact.json` | box (5 views) | 5 cases | unique sharp exact | 0.000e0–8.379e-15 | Point-to-segment Hausdorff |
| `goldens/hlr_exact.json` | prism (4/5 views) | 4 cases | unique sharp exact | 0.000e0–3.972e-15 | `oblique`: 2.996e0 (`v`), 7.693e-1 (`h`) |
| `goldens/hlr_exact.json` | front `out_v` | 5 shapes | 5/5 exact | — | cyl=2, cone=2, sph=2, tor=7, comp=2 |

Note: `oracle/Makefile` does not include `-lTKHLR` and was not edited; oracle binaries are built directly with:
```sh
OCCT=$HOME/.local/opt/occt-8.0.2
g++ -O2 -std=c++17 -ffp-contract=off -fno-fast-math -I$OCCT/include/opencascade \
  oracle/<name>.cpp -o oracle/bin/<name> \
  -L$OCCT/lib -Wl,--disable-new-dtags,-rpath,$OCCT/lib \
  -lTKHLR -lTKernel -lTKMath -lTKG2d -lTKG3d -lTKGeomBase -lTKBRep \
  -lTKGeomAlgo -lTKTopAlgo -lTKPrim -lTKBO -lTKBool -lTKShHealing -lTKMesh -lTKFillet -lTKOffset
```

## 10. Benchmarks

Single-threaded, best of 5, identical splitmix64 `Rng` inputs (`oracle/hlr_bench.cpp` vs `crates/occt-hlr/examples/bench.rs`):

| Benchmark | C++ OCCT 8.0.2 (ns/op) | Rust `occt-hlr` (ns/op) | Ratio (C++/Rust) | Checksum (both) |
| --- | ---: | ---: | ---: | ---: |
| `project_xyz` | 5.0 | 3.7 | **1.35× faster** | `7112.0692756533` |
| `contana_sphere` | 31.8 | 38.1 | 0.83× | `40320.3356793180` |
| `edge_status_hide` | 173.3 | 50.5 | **3.43× faster** | `30000.0000000000` |
| `poly_hlr_box_iso` | 23591.1 | 13649.2 | **1.73× faster** | `154500.0000000000` |

## 11. Not ported and Gaps and follow-ups

- **Not ported / deferred branches**:
  - `HLRTopoBRep` (topological outliner / pcurve builder for exact silhouette edge splitting into hiding faces).
  - Exact curved-surface hiding (`HLRBRep_Hider` currently performs exact hiding for planar faces via 2D line-line splitting + point-in-polygon + Z-ray depth test; curved hiding surfaces and `HLRBRep_CInter` / `InterCSurf` exact intersections are deferred).
  - Isoparametric line generation (`IsoLineVCompound`/`IsoLineHCompound` return empty vectors).
  - `HLRBRep_PolyAlgo::MoveOrInsertPoint` surface re-projection via `myBSurf`/`myBCurv` Newton refinement (linear interpolation is used on `RawPolyShape`, causing small chord shifts on coarse `deflection=0.5` curved meshes and occasionally classifying borderline silhouette chords as `out_h`).
  - Seam-edge dual-polygon export in `oracle/hlr_poly.cpp`: `BRep_Tool::PolygonOnTriangulation(e, t1, loc1)` returns the same first polygon for both sides of a closed-face seam edge (`f1 == f2`), preventing `UpdateEdgesBiPoints` from detecting outline promotion across the seam (leaving seam segments in `rgn_v`/`rgn_h` instead of promoting them to `v`/`h`).
- **Follow-ups**:
  - Investigate `prism oblique` hiding classification in exact `Hider::hide` (`hd_v=2.996e0`, `hd_h=7.693e-1`, whereas `hlr_poly` achieves `0.000e0`).
  - Replace chord-only `seg_hausdorff` in `tests/hlr_exact.rs` with sampled curve-point Hausdorff for `Circle`/`Ellipse`/`BSpline` buckets.
  - Export distinct seam-edge UV/node polygons in `oracle/hlr_poly.cpp` and add surface re-projection to `HlrPolyAlgo` for curved meshes to close the remaining gap on cylinders, cones, spheres, and tori.
  - Add `HLRBRep_PolyAlgo` `load_with_mesh` vertex-normal evaluation via `BRepAdaptorSurface::d1` when meshing directly with `occt-mesh`.
