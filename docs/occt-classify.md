# occt-classify: point classification in faces and solids

`crates/occt-classify` ports OCCT 8.0.2's point classification:

- **2D, point in face:** BRepClass_FaceClassifier and the classes under it, with TopTrans_CurveTransition.
- **Polygon classifier:** BRepTopAdaptor_FClass2d with CSLib_Class2d.
- **3D, point in solid:**
  - BRepClass3d_SolidClassifier, SClassifier and SolidExplorer.
  - The BndBoxTree vertex/edge selectors over NCollection_UBTree.
  - IntCurvesFace_Intersector, and IntCurveSurface for lines against planes, cylinders, cones, spheres and tori.
  - BRepClass3d_Intersector3d and SolidPassiveClassifier.

The port was checked against OCCT 8.0.2 with four oracles on 331 faces and 117 shapes. They cover primitives, prisms, revolutions, moved copies, plates with holes and faces of OCCT's `data/occ` files.

| Measure | Result |
|---|---|
| States compared | 79,185 point states plus every line query, **0 mismatches** |
| Values compared | **273,547, all bit-identical (0 ulps)** |
| OCCT throws | 9, all agreed |

The polyhedral path of IntCurveSurface is not ported. It is needed for solids with faces on B-spline, extrusion or revolution surfaces, and the port returns `Error::NotImplemented` for it. In the goldens this affects 11 of 78 solids.

## Design notes

- **Mutable state carried between calls.** OCCT keeps mutable state from one call to the next in several places, and the port keeps it too:
  - the explorer's `myParamOnEdge`;
  - the unrestricted intersectors rebuilt by `OtherSegment`'s `aTestInvert` pass;
  - each TopolTool's lazily built FClass2d;
  - IntCurvesFace_Intersector's `myIsParallel`;
  - BRepClass_Intersector's appended CheckOn point;
  - the 2D classifier's curve transition.

  Because of this, a `SolidClassifier` returns OCCT's results only for OCCT's own sequence of calls. The oracles run one classifier per shape over the whole point sequence, and the tests replay that same sequence.
- **Analytic-only intersector.** `CurvesFaceIntersector` handles only the line case. `CurvesFaceIntersector::new` is the UseBToler-false intersector BRepClass3d_SolidExplorer builds; `with_tolerance(face, tol, restr, use_btoler)` is the general constructor, and its UseBToler path (InternalCall's second classification of a hit at the largest edge tolerance, kept ON only when an edge's 3D curve passes within it) is what LocOpe_CSIntersector uses for the prism feature (occt-feat). A face on another surface type gets an intersector whose `perform` returns `Error::NotImplemented`. OCCT would build a polyhedron at that point.
- **Abstract adaptors become concrete types.** OCCT's `IntCurveSurface_HInter` is templated on the curve tool; it becomes a line-specific `LineSurfInter`. Extrema's curve tool reaches a `BRepAdaptor_Curve` through the `EdgeCurve` wrapper, which implements `occt_extrema::CurveTool`.
- **Random numbers are reproduced.** The edge/vertex tree is filled in NCollection_UBTreeFiller's random order, which uses `std::mt19937` with its default seed. The tree's shape decides the order in which the line selector meets edges, and that order is visible in the results. `ubtree.rs` therefore carries a Mersenne Twister, checked against the C++ standard's 10000th value. It also carries math_BullardGenerator, which PerformInfinitePoint uses.

## Ported files

| OCCT 8.0.2 | Rust | Notes |
|---|---|---|
| BRepClass_FaceClassifier, BRepClass_FClassifier, TopClass_FaceClassifier.pxx | `brep_class.rs` (`FaceClassifier`) | 2D and 3D (Extrema_ExtPS) entry points |
| BRepClass_FaceExplorer, BRepClass_Edge | `brep_class.rs` | CheckPoint, Segment / OtherSegment probing, SetNextEdge |
| BRepClass_Intersector | `brep_class.rs` (`Intersector`) | line vs pcurve with IntRes2d / Geom2dInt, CheckOn, RefineTolerance, CheckSkip |
| BRepClass_FClass2dOfFClassifier, BRepClass_FacePassiveClassifier (TopClass_Classifier2d.pxx) | `brep_class.rs` (`FClass2d`) | |
| TopTrans_CurveTransition | `top_trans.rs` | |
| BRepTopAdaptor_FClass2d, CSLib_Class2d | `fclass2d.rs` | without the GCPnts refinement of thin wires |
| GeomLProp_CLProps2d (LProp_CurveUtils) | `lprop.rs` | private helper |
| Extrema_ExtPC2d, Extrema_ExtPElC2d, Geom2dAPI_ProjectPointOnCurve | `ext_pc2d.rs`, `extrema2d.rs` | private helpers |
| BRepClass3d_SolidClassifier, BRepClass3d_SClassifier | `brep_class3d.rs` (`SolidClassifier`) | Perform, PerformInfinitePoint, GetTransi, GetAddToParam, FaceNormal |
| BRepClass3d_SolidExplorer | `brep_class3d.rs` (`SolidExplorer`) | InitShape, Segment / OtherSegment, PointInTheFace, FindAPointInTheFace, ClassifyUVPoint |
| BRepClass3d_BndBoxTree (selectors) | `brep_class3d.rs` | Extrema_ExtPC on edges, Extrema_ExtCC / ExtPElC against the line |
| BRepClass3d_Intersector3d, BRepClass3d_SolidPassiveClassifier | `brep_class3d.rs` | |
| IntCurvesFace_Intersector | `brep_class3d.rs` (`CurvesFaceIntersector`) | line, analytic surfaces, UseBToler false and true |
| BRepTopAdaptor_TopolTool (Classify) | `brep_class3d.rs` (`TopolTool`) | |
| IntCurveSurface_HInter, IntCurveSurface_Inter.pxx / InterUtils.pxx, IntCurveSurface_Intersection | `int_curve_surface.rs` | line case; PerformConicSurfLine with IntAna |
| Extrema_ExtCC (line case), Extrema_ExtElC (Lin/Lin, Lin/Circ, Lin/Elips), Extrema_ExtElC2d (Lin2d/Circ2d) | `ext_cc.rs` | PrepareResults, PrepareParallelResult |
| NCollection_UBTree, NCollection_UBTreeFiller, std::mt19937, math_BullardGenerator | `ubtree.rs` | |

## How bit-identity is kept

- **Unchecked directions.** `gp_Dir` / `gp_Dir2d` built inside OCCT's release code have their zero checks compiled out. `util::dir_nc` and `dir2d_nc` reproduce this, keeping the `1 ± Resolution` fast path that skips normalisation. `gp_Dir::Crossed` in GetTransi is done the same way.
- **Same libm calls.**
  - `ExtremaExtElC_TrigonometricRoots` re-evaluates its roots with `sincos`, as the OCCT binary does, through `elclib::sin_cos`.
  - `refine_dir` snaps near-axis directions with `RealEpsilon` = `f64::EPSILON`.
- **Same order of operations:**
  - ComputeTransitions scales each vector by its largest component before the dot product.
  - PARAMEQUAL duplicate removal.
  - IntCurvesFace's insertion sort (`wi >= W`).
  - GetAddToParam's eight box corners.
  - Trans's reversal for a negative parameter.
- **Transformed geometry.** FaceNormal, OtherSegment and FindAPointInTheFace each get the surface through the same route as OCCT:
  - FaceNormal evaluates `BRep_Tool::Surface(F)` (a transformed copy, through `bt::surface_transformed`).
  - OtherSegment projects with `GeomAdaptor_Surface(BRep_Tool::Surface(F))` on its natural bounds.
  - FindAPointInTheFace evaluates the BRepAdaptor_Surface: untransformed, then moved.

  The moved solids in the goldens exercise all three.

## Exceptions and the release build

- **Only throws that survive a release build.** OCCT's release build defines `No_Exception`, which compiles out the `*_Raise_if` checks in its .cxx files and in the headers they inline. The port raises only the throws that remain:
  - StdFail_NotDone in the accessors that throw explicitly;
  - Standard_ConstructionError from `GeomAdaptor_Curve::Load` on a reversed range (the 9 throws agreed in `classify_lines`, which come from line ranges the oracle draws negative).
- **Unported paths.** These return `Error::NotImplemented`, including the ones occt-extrema does not port (`From<occt_extrema::Error>` maps them).
- **Line/torus fallback.** OCCT falls back to the polyhedron when `IntAna_IntLinTorus` is not done. The port returns `NotImplemented` there; this never occurred in the goldens.

## Faithful quirks

- **Edge and segment state:**
  - TopClass_FaceClassifier keeps one BRepClass_Edge for the whole classification, so a stale next edge can remain.
  - BRepClass_Intersector's CheckOn appends without clearing.
  - TopTrans_CurveTransition lives on in the classifier.
- **TopolTool's tolerance.** BRepTopAdaptor_TopolTool builds its FClass2d with the tolerance of its first `Classify` call: 0 from `Perform` (UseBToler false), or 1e-7 from `ClassifyUVPoint`. It then keeps that FClass2d for all later calls.
- **`myIsParallel` is sticky.** IntCurvesFace_Intersector writes `myIsParallel` only when the line meets the surface nowhere, and never resets it.
- **SolidExplorer::OtherSegment:**
  - The nearest Extrema_ExtPS solution starts at index 1 without the UV bounds check that the others get.
  - `encoreuneface` reads `More()` before `Next()`, so it is always true and the fallback after it is dead code.
  - `myParamOnEdge` steps 0.512345 → 0.4 → 0.6 → … → 0.9, then halves, and keeps its value for later points. In the goldens 75 points end with 0.4 or 0.6.
  - The `aTestInvert` pass replaces a face's intersector with an unrestricted one, and keeps it.
- **SClassifier:**
  - `myFace` is not cleared when the vertex/edge selector finds the point ON, or when the explorer rejects.
  - In the parallel case, a `break` leaves the face loop.
- **`FindAPointInTheFace`'s loop** `while (APointExist)` exits only through returns. Its FClass2d is rebuilt on every turn in OCCT and once in the port; the result is the same because the object does not change after it is built.
- **Seam edges count twice.** `MapShapesAndAncestors` lists a seam edge's face twice, so `ffs.Extent() == 2` with `f1 == f2`.
- **BRepClass3d_Intersector3d:**
  - `done` and `hasapoint` are never reset by a new Perform.
  - A tangent transition on a reversed face becomes `In`.
  - Its 2D classifier is shared by all the points of one Perform.

## Different from OCCT

- A line that passes a quad of the surface's net without hitting it is followed from the quad's point nearest to the
  line, not from its middle: along the crest of a thread the cells are long and narrow, and a ray that enters at a
  shallow angle was lost.

## OCCT undefined behaviour excluded from the goldens

All five classify oracles were built with `-fsanitize=address,undefined` and run in full. The four golden oracles produce output identical to the plain build. One report came up, and was fixed before that comparison:

- **Uninitialised `Position()`.** `BRepClass_FClassifier::Position()` is uninitialised when no edge was found (IntRes2d_Position loaded as 538275). `classify_face` now records `pos: -1` when there is no edge; the test compared pos only with an edge anyway. The port returns `None` there.

Two more cases were kept out of the goldens by construction:

- **Uninitialised transition.** `BRepClass3d_Intersector3d::Transition()` is uninitialised until a point is found, so the oracle records the intersector's point fields only when `HasAPoint()`.
- **Out-of-range reads.** `BRepTopAdaptor_FClass2d.cxx` defines `No_Standard_OutOfRange`, so a wire whose sampling keeps fewer than 2 points reads a sequence out of range. The port returns `Err` there; no golden reaches it.

## Private helpers (follow-ups for other crates)

| Helper | Belongs in |
|---|---|
| `util::BRepAdaptorSurface` (stand-in written before occt-brepadaptor landed; same arithmetic) | switch to `occt_brepadaptor::BRepAdaptorSurface` |
| `ext_pc2d.rs` (Extrema_ExtPC2d), `extrema2d.rs` (Extrema_ExtPElC2d, Geom2dAPI_ProjectPointOnCurve) | occt-extrema |
| `ext_cc.rs` (Extrema_ExtElC line cases, Extrema_ExtCC line case, Extrema_ExtElC2d Lin2d/Circ2d) | occt-extrema |
| `brep_class3d::EdgeCurve` (Extrema curve tool over BRepAdaptor_Curve) | occt-brepadaptor or occt-extrema |
| `lprop.rs` (GeomLProp_CLProps2d) | a future LProp crate |
| `top_trans.rs` (TopTrans_CurveTransition) | occt-topo / a TopAlgo crate |
| `ubtree.rs` (NCollection_UBTree / UBTreeFiller, mt19937, math_BullardGenerator) | occt-math / a collections crate |
| `int_curve_surface.rs` (IntCurveSurface, line case) | a future IntCurveSurface crate |

## Tests and agreement

| Golden (oracle) | Cases | States compared | Values | Bit-identical | Worst | OCCT throws agreed | Not ported |
|---|---|---|---|---|---|---|---|
| `classify_face` (`classify_face.cpp`) | 194 faces, 18,322 points, 5,412 traces | 18,322, 0 mismatches | 235,033 | 100% | 0 ulps | 0 | 0 |
| `classify_fclass2d` (`classify_fclass2d.cpp`) | 137 faces, 8,041 points × 4 queries + CSLib | 54,421, 0 mismatches | 548 | 100% | 0 ulps | 0 | 0 |
| `classify_solid` (`classify_solid.cpp`) | 78 solids (39 moved), 7,577 points + infinite point | 6,442 (state, raw state, face, first face), 0 mismatches | 6,442 (`myParamOnEdge`) | 100% | 0 ulps | 0 | 1,202 points on 11 solids¹ |
| `classify_lines` (`classify_lines.cpp`) | 4,414 line/face queries, 2,421 line/edge queries, 390 passive lines (1,370 Compare) | 0 mismatches | 31,524 | 100% | 0 ulps | 9 | 203 face, 90 edge, 70 passive queries² |

¹ Each of these solids is skipped from its first unported query onwards, because the explorer's state would no longer follow OCCT's:

- 6 prisms of B-spline loops stop at Extrema_ExtPExtS.
- 5 prisms and revolutions whose plate has a B-spline hole stop at the polyhedron.

² Faces on extrusion or revolution surfaces need the polyhedron; B-spline edges need Extrema_ECC.

Coverage of the 3D goldens:

- **classify_solid:**
  - Raw SClassifier states: ON 3,401, OUT 3,218, IN 955, rejected/faulty 3.
  - Infinite point: OUT on all 78 solids.
  - First face index 0..8.
- **classify_lines:**
  - 503 tangent transitions and 278 ON states.
  - 2,698 queries with the parallel flag set.
  - 722 parallel line/edge cases.

Points are weighted to vertices, edges and face points, with offsets from 1e-12 to 0.5 along normals on both sides.

`cargo test -p occt-classify --release` runs 5 tests (4 goldens plus the mt19937 reference value) in about 0.6 s. `cargo clippy -p occt-classify --all-targets` reports no warnings.

## Benchmarks

`examples/bench.rs` and `oracle/classify_bench.cpp` run the same workloads on `goldens/classify_bench.brep` (30 primitive solids, 110 faces). The checksums are equal (110, 116311, 4132, 30, 40940). Times are best of 5, release builds, same machine:

| Workload | OCCT ns/op | Rust ns/op | Rust / OCCT |
|---|---|---|---|
| `fclass2d_init`: BRepTopAdaptor_FClass2d(F, 1e-7) | 6,600 | 4,620 | 0.70 |
| `fclass2d`: FClass2d::Perform | 185 | 176 | 0.95 |
| `face_classify`: BRepClass_FaceClassifier | 3,750 | 2,630 | 0.70 |
| `solid_init`: BRepClass3d_SolidClassifier(S) | 10,200 | 7,040 | 0.69 |
| `solid_classify`: Perform at a 4×4×4 grid | 9,800 | 5,780 | 0.59 |

The Rust side is faster mainly because there are no handle allocations: intersectors and adaptors are plain values. There is also no polyhedron set-up, but none is built for these analytic solids in OCCT either.

## Not ported

- **IntCurveSurface's polyhedral path.** This covers IntCurveSurface_ThePolyhedronOfHInter, Intf_Tool::LinBox, Bnd_BoundSortBox, the polygon/polyhedron interference and the exact refinement (TheExactHInter, TheCSFunction). It is needed for:
  - 3D classification of solids with B-spline, Bezier, extrusion, revolution or offset faces;
  - cones with a half-angle within 1e5·Precision::Angular of π/2;
  - lines that IntAna_IntLinTorus cannot solve.
- **IntCurvesFace_Intersector, other cases:**
  - the `UseBToler = true` branch (GeomAPI_ProjectPointOnCurve on the edges);
  - `Perform(Adaptor3d_Curve)` for curves other than lines.
- **Extrema_ExtCC, other curve pairs:**
  - line against hyperbola or parabola;
  - circle against circle;
  - free-form edges (Extrema_ECC).

  Edges of those kinds in a solid make the line selector return NotImplemented.
- **Extrema_ExtPS on extrusion and revolution surfaces (Extrema_ExtPExtS / ExtPRevS / GenExtPS).** This lives in occt-extrema; the explorer reaches it in OtherSegment.
- **BRepTopAdaptor_FClass2d refinement.** Its GCPnts_QuasiUniformDeflection refinement of thin wires is not ported; no golden face reaches it.
- **Other entry points:**
  - BRepClass3d::OuterShell (simple, but untested here: it needs multi-shell solids);
  - BRepTopAdaptor_TopolTool beyond Classify;
  - the `MARCHEPASSIUNESEULEFACE` code (compiled out in OCCT).

## Gaps and follow-ups

- **Polyhedral path.** Port IntCurveSurface's polyhedral path (Intf, Bnd_BoundSortBox, the polyhedron and the exact solver). It would lift the 11 skipped solids and the 363 skipped line queries, and allow classification of solids from STEP files with B-spline faces.
- **Extrema gaps.** Extrema_ECC and Extrema_ExtPExtS / ExtPRevS in occt-extrema would close the remaining gaps of the selector and the explorer.
- **Shared adaptor.** Switch `util::BRepAdaptorSurface` to occt-brepadaptor's (the arithmetic is the same), and move the private helpers listed above to their crates.
