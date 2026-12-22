# occt-mesh

Rust port of Open CASCADE Technology (OCCT) 8.0.2 `ModelingAlgorithms/TKMesh` (`IMeshData`, `IMeshTools`, `BRepMeshData`, and `BRepMesh`), implementing the incremental B-Rep tessellation pipeline (default Watson constrained Delaunay algorithm).

Across two golden suites (`mesh_tools.json`, 486 KB; `mesh_shapes.json`, 240 KB), `occt-mesh` matches **100.00% (0 ULPs)** on all 5,052 tool floating-point values (`int_lin_lin`, `int_seg_seg`, `sq_defl`, `make_circle`, `normal`), **304/304** classifier states, **454/454** exact triangles across 13 standalone 2D Delaunay cases, **21/21** shape status masks, **65/65** exact face node counts (1,929 vs 1,929), **65/65** exact face triangle counts (2,584 vs 2,584), **1,212/1,212** face normals (0 ULPs), **3,857/3,858** UV coordinates (99.97%, worst 4 ULPs from 15-digit `.brep` text rounding), and **5,783/5,787** 3D node coordinates (99.93%, worst 14 ULPs from 15-digit `.brep` text rounding). `cargo clippy -p occt-mesh --all-targets -- -D warnings` is clean (0 warnings, 0 errors).

## Design notes

- **No mutation of `occt-topo`:** Output triangulations (`Triangulation`: 3D nodes, UV nodes, 1-based triangles, deflection), edge polygons on triangulation (`PolygonOnTriangulation`), and free-edge 3D polygons (`Polygon3D`) are stored in `MeshResult` rather than attached to `BRep_TFace` / `BRep_TEdge`. `MeshResult::triangulation_for_face(&Face)` applies the face occurrence's `Location` transform to match `BRep_Tool::Triangulation(face, loc)` + node transform.
- **Arena-indexed discrete model:** `ModelData` owns `Vec<FaceData>`, `Vec<EdgeData>`, and nested `WireData`/`PCurveData`/`CurveData` indexed by `usize`, avoiding `Rc<RefCell<...>>` overhead while mirroring OCCT's shared `IEdgeHandle`/`IFaceHandle`/`IPCurveHandle` topology.
- **Edge/face identity:** `model_builder` keys edges by `(tshape_addr, location.hash_code())` matching `TopTools_ShapeMapHasher`, so opposite edges sharing a `TShape` under different `Location`s (e.g. `prism_lshape`, `revol_cone_part`) remain distinct `EdgeData` records. Faces are deduplicated by `tshape_addr` (matching `IMeshTools_ShapeExplorer`) so shared instanced faces (e.g. prism top/bottom caps) are meshed once in local coordinates and transformed on lookup.
- **Deterministic collections:** `BTreeSet`/`BTreeMap` replace OCCT hash maps where iteration order affects triangle or link numbering (e.g. `elements_of_domain`, `links_of_domain`, `loop_edges`).
- **Reused crates:** `occt-gp`, `occt-math`, `occt-bspl`, `occt-geom`, `occt-topo`, `occt-bnd`, `occt-brepadaptor`, `occt-brepbuilder2` (`GCPnts_TangentialDeflection`, `GCPnts_AbscissaPoint`), `occt-extrema2` (`LocateExtPC`, `AdCurve`), `occt-classify` (`CSLibClass2d`), `occt-sewing` (`CellFilter`), and `occt-shapeanalysis` (`outer_wire`, `ShapeAnalysisWire`, `WireOrder`, `WireData`).

## Ported files

| OCCT 8.0.2 source file(s) | Rust module |
|---|---|
| `IMeshData_Status.hxx`, `IMeshData_{Model,Face,Wire,Edge,PCurve,Curve}.*`, `IMeshTools_{Parameters,MeshAlgoType}.hxx`, `BRepMeshData_*` | `src/data.rs` |
| `BRepMesh_GeomTool.{hxx,cxx}` | `src/geom_tool.rs` |
| `TKMath/CSLib/CSLib.cxx` (`Normal` D1/D2), `TKGeomBase/GeomLib/GeomLib.cxx` (`NormEstim`) | `src/cslib.rs` (private helper) |
| `BRepMesh_Circle.hxx`, `BRepMesh_CircleInspector.hxx`, `BRepMesh_CircleTool.{hxx,cxx}` | `src/circle_tool.rs` |
| `BRepMesh_DegreeOfFreedom.hxx`, `BRepMesh_Vertex.hxx`, `BRepMesh_VertexInspector.hxx`, `BRepMesh_VertexTool.{hxx,cxx}` | `src/vertex_tool.rs` |
| `BRepMesh_{OrientedEdge,Edge,Triangle,PairOfIndex}.hxx`, `BRepMesh_DataStructureOfDelaun.{hxx,cxx}`, `BRepMesh_SelectorOfDataStructureOfDelaun.{hxx,cxx}` | `src/ds.rs` |
| `BRepMesh_MeshTool.{hxx,cxx}` | `src/mesh_tool.rs` |
| `BRepMesh_Delaun.{hxx,cxx}` | `src/delaun.rs` |
| `BRepMesh_Classifier.{hxx,cxx}` | `src/classifier.rs` |
| `BRepMesh_{Default,Cylinder,Cone,Sphere,Torus,NURBS,BoundaryParams,Extrusion,Undefined}RangeSplitter.{hxx,cxx}` | `src/range_splitter.rs` |
| `BRepMesh_ShapeTool.{hxx,cxx}`, `BRepMesh_Deflection.{hxx,cxx}` | `src/shape_tool.rs` |
| `BRepMesh_CurveTessellator.{hxx,cxx}`, `BRepMesh_EdgeParameterProvider.hxx`, `BRepMesh_EdgeDiscret.{hxx,cxx}` | `src/edge_discret.rs` |
| `IMeshTools_ShapeExplorer.cxx`, `BRepMesh_ModelBuilder.{hxx,cxx}`, `BRepMesh_ShapeVisitor.{hxx,cxx}` | `src/model_builder.rs` |
| `BRepMesh_FaceChecker.{hxx,cxx}`, `BRepMesh_ModelHealer.{hxx,cxx}` | `src/model_healer.rs` |
| `BRepMesh_ModelPreProcessor.{hxx,cxx}` | `src/model_pre_processor.rs` |
| `BRepMesh_{Base,DelaunayBase,NodeInsertion,DelaunayNodeInsertion,DelaunayDeflectionControl}MeshAlgo.*`, `BRepMesh_MeshAlgoFactory.cxx`, `BRepMesh_FaceDiscret.cxx` | `src/face_discret.rs` |
| `BRepMesh_ModelPostProcessor.{hxx,cxx}` | `src/model_post_processor.rs` |
| `BRepMesh_Context.{hxx,cxx}`, `IMeshTools_MeshBuilder.{hxx,cxx}`, `BRepMesh_IncrementalMesh.{hxx,cxx}` | `src/incremental_mesh.rs` |

## How bit-identity is kept

- **Same operation order:** Exact translation of `IntLinLin`, `IntSegSeg`, `classifyPoint`, `SquareDeflectionOfSegment`, `MakeCircle`, `CSLib::Normal`, `BRepMesh_Delaun` predicates, and range-splitter arithmetic with no FMA contraction.
- **Exact vertex insertion order:** `heap_sort_vertices` reproduces libstdc++ `std::make_heap` + `std::sort_heap` order on `x + y`, producing identical Delaunay edge flips and tie-breaking (`454/454` triangles exact in `delaun2d`).
- **3D vs CurveOnSurface discretization:** `edge_discret` and `model_healer::amplify_edge` pass `None` for the face when `edge.same_param` is true (matching `BRepMesh_EdgeDiscret.cxx:57`), avoiding 1-ULP drift from evaluating `CurveOnSurface` instead of the 3D `Geom_Circle`.
- **Exact in-memory primitives vs `.brep` text rounding:** OCCT's `BRepTools::Write` prints edge parameter bounds and vertex coordinates with `%.15g` (15 digits instead of 17). For primitives that `occt-prim` constructs directly (`box`, `cyl`, `cone`, `sphere`, `torus`), `mesh_shapes.rs` constructs them in memory so edge parameter spans match bit-for-bit (notably `sphere_part_0.3_0.6`, where `1.2000000000000002 / 0.3 = 4.000000000000001 -> ceil = 5` vs rounded `1.2 / 0.3 = 4.0 -> ceil = 4`). The two freeform/revolved cases still loaded from `.brep` text (`bspline_0.2_0.5`, `revol_cone_part`) account for all 4 node ULP diffs (max `1.943e-16`) and the 1 UV ULP diff (`3.553e-15`).

## Exceptions and the release build

- `CurveTessellator::new` returns `Err(Error::Failure(...))` when `params.min_size <= 0.0` (matching OCCT's `throw Standard_Failure`).
- `IncrementalMesh::with_parameters` calls `Parameters::init()` before running, matching `BRepMesh_IncrementalMesh::initParameters()`.
- Null/empty shapes return `STATUS_NO_ERROR` with 0 faces (matching `null_shape` in the golden).

## Faithful quirks

- `CircleInspector::inspect` (`src/circle_tool.rs`): keeps OCCT's `(dx*dx + dy*dy) - r*r <= mySqTolerance` check (`BRepMesh_CircleInspector.hxx:112`).
- `Delaun::init_circles_tool` (`src/delaun.rs`): keeps OCCT's unreachable `else if (nb_nodes > 1000)` branch (`BRepMesh_Delaun.cxx:290-297`), so `scaler` is 2 for `<= 100` nodes and 5 otherwise.
- `RangeSplitter::gen_torus_nodes` (`src/range_splitter.rs`): keeps `dv = old_dv` (`BRepMesh_TorusRangeSplitter.cxx:39-40`).
- `FaceMesher::fix_seam_edge_orientation` (`src/face_discret.rs`): matches OCCT's endpoint coincidence check returning `Orientation::Internal` for collapsed seam pcurves.
- `Classifier::perform` (`src/classifier.rs`): treats `Class2dResult::Uncertain` (`SiDans == 0`, point ON boundary) as `State::Out`.
- `RangeSplitter::gen_sphere_nodes` (`src/range_splitter.rs`): upper loop bound is `range.1 - Precision::PConfusion()` (`BRepMesh_SphereRangeSplitter.hxx:45`).

## OCCT undefined behaviour excluded from the goldens

Both oracles (`oracle/mesh_tools.cpp`, `oracle/mesh_shapes.cpp`) and the benchmark (`oracle/mesh_bench.cpp`) were compiled with `-fsanitize=address -g -O1 -ffp-contract=off -fno-fast-math` and executed with `ASAN_OPTIONS=detect_leaks=0`. **Zero AddressSanitizer errors** were observed on any case.

## Private helpers that belong in another crate

- `src/cslib.rs`: `CSLib::Normal` (D1 and D2 overloads) and `GeomLib::NormEstim` belong in `occt-geom` / `occt-approx2` (note: `occt-geomfill` and `occt-brepbuilder2` also carry private CSLib helpers).
- `compute_shape_bbox_fallback` in `src/model_builder.rs`: sampled fallback bounding box for `Bezier`/`BSpline` faces because `occt_bnd::brep_bnd_lib::add` currently returns void on freeform surfaces (tracked in `STATUS.md`).
- `reverse_sort_faces` in `src/model_builder.rs`: `BRepLib::ReverseSortFaces` bucket sort belongs in `occt-brepbuilder2`.

## Tests and agreement

Run with `cargo test --release -p occt-mesh -- --nocapture`.

| Suite / check | Cases | Values compared | Bit-identical | Worst ulps | Max abs | Errors / flags |
|---|---:|---:|---:|---:|---:|---|
| `mesh_tools::int_lin_lin` | 407 | 1,616 | 100.00% | 0 | 0 | 407/407 flags exact |
| `mesh_tools::int_seg_seg` | 660 | 280 | 100.00% | 0 | 0 | 660/660 flags exact |
| `mesh_tools::sq_defl` | 204 | 204 | 100.00% | 0 | 0 | — |
| `mesh_tools::make_circle` | 407 | 1,212 | 100.00% | 0 | 0 | 407/407 ok flags exact |
| `mesh_tools::normal` | 290 | 1,740 | 100.00% | 0 | 0 | 290/290 ok flags exact |
| `mesh_tools::classifier` | 4 wires | 304 queries | 100.00% exact | — | — | — |
| `mesh_tools::delaun2d` | 13 sets | 454 tris | 100.00% exact | — | — | — |
| `mesh_shapes` (status) | 21 shapes | 21 | 100.00% exact | — | — | — |
| `mesh_shapes` (counts) | 65 faces | 1,929 nodes / 2,584 tris | 65/65 exact | — | — | — |
| `mesh_shapes` (normals) | 65 faces | 1,212 | 100.00% | 0 | 0 | — |
| `mesh_shapes` (3D nodes) | 65 faces | 5,787 | 99.93% (5,783/5,787) | 14 | 1.943e-16 | 4 diffs from `.brep` `%.15g` rounding on `bspline_0.2_0.5` |
| `mesh_shapes` (UV nodes) | 65 faces | 3,858 | 99.97% (3,857/3,858) | 4 | 3.553e-15 | 1 diff from `.brep` `%.15g` rounding on `revol_cone_part` |

Watertight quantized edge checks match OCCT exactly on every closed solid:
- `box_0.1_0.5`: 0/18 open/non-manifold edges (OCCT: 0/18)
- `prism_lshape`: 0/30 open/non-manifold edges (OCCT: 0/30)
- `torus_full_0.4_0.8`: 0/864 open/non-manifold edges (OCCT: 0/864)
- `cone_apex_0.2_0.5`: 1/153 (OCCT: 1/153 — pole/seam)
- `sphere_full_0.3_0.6`: 2/336 (OCCT: 2/336 — poles/seam)
- `sphere_full_0.1_0.4`: 2/789 (OCCT: 2/789 — poles/seam)

## Threads

- Faces are meshed at the same time (`Parameters::in_parallel`, on by default; OCCT's default is off). Each face writes only
  to its own data, and the pcurve node indices are stored afterwards in face order, so the mesh is bit-identical for any
  number of threads (`tests/parallel.rs`). `occt_parallel::set_threads` or `OCCT_THREADS` sets the count.
- Edge discretization, healing and post-processing stay sequential.
- `FaceChecker` finds candidate segment pairs with a sweep along X instead of testing every pair.

## Benchmarks

`oracle/mesh_bench.cpp` (compiled `-O2 -ffp-contract=off -fno-fast-math`) vs `crates/occt-mesh/examples/bench.rs` (default release profile, no LTO), best of 5, single-threaded (`inParallel = false`).

| Benchmark | OCCT ns/op | Rust ns/op | OCCT / Rust | Checksum |
|---|---:|---:|---:|---|
| `box_0.1_0.5` | 417,181.8 | 155,121.5 | **2.69x** | `17650437768188896660` (match) |
| `cyl_0.05_0.2` | 1,392,203.9 | 1,508,534.0 | 0.92x | `11364290071672485258` (match) |
| `cone_0.1_0.4` | 1,184,686.2 | 1,430,012.9 | 0.83x | `6396388039868169647` (match) |
| `sphere_0.1_0.4` | 1,302,115.9 | 1,704,701.9 | 0.76x | `370949543430` (match) |
| `torus_0.2_0.5` | 4,097,144.1 | 5,357,459.3 | 0.76x | `958944032471` (match) |

## Not ported & gaps and follow-ups

- **Not ported:**
  - `BRepMesh_Delabella*` and `delabella.cpp` (optional secondary 2D triangulator; default Watson algorithm is ported).
  - `BRepMesh_DiscretFactory`, `BRepMesh_DiscretAlgoFactory`, `BRepMesh_IncrementalMeshFactory`, `BRepMesh_DiscretRoot` (plugin/factory registration boilerplate).
  - `BRepMesh_Triangulator` (standalone 3D polygon helper not used by `IncrementalMesh`).
  - `BRepMesh_EdgeTessellationExtractor` and reuse of existing `Poly_Triangulation` / `Poly_Polygon3D` stored on `occt-topo` TShapes (since `occt-topo` does not yet store triangulations/polygons).
- **Follow-ups:**
  - Add `Poly_Triangulation`, `Poly_Polygon3D`, and `Poly_PolygonOnTriangulation` storage to `occt-topo` (with `BRep_Builder::UpdateFace`/`UpdateEdge` and `BRepLib::UpdateDeflection`) so `IncrementalMesh` can attach triangulations directly to shapes and support incremental reuse.
  - Extend `occt-bnd`'s `BRepBndLib::Add` to cover `Bezier`/`BSpline`/swept surfaces so `model_builder` can drop `compute_shape_bbox_fallback`.
  - Deduplicate `src/cslib.rs` into a shared lower crate alongside `occt-geomfill` / `occt-brepbuilder2`.
  - Add true non-canonized `SurfaceOfRevolution`, `SurfaceOfExtrusion`, and spindle torus (`R < r`) golden cases.
  - Benchmark with `profile.release.lto = "fat"` and tune `Delaun`'s `BTreeSet`/`HashMap` lookups (currently 0.76–0.92x OCCT on curved primitives vs 2.69x faster on boxes).
