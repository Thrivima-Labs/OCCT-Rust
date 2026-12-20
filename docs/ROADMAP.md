# Roadmap

What remains, in dependency order, sized from the OCCT 8.0.2 source (lines of .cxx/.hxx/.lxx/.gxx/.pxx per
package). OCCT's modelling stack is ~1.82 M lines; about 153 k lines of packages are ported (~8%, a slight overcount
since some packages are partly done). The finished layers were the most regular code; the ones below get harder per
line (tolerances, special cases, iterative and parallel algorithms).

## Milestones

| # | Milestone | Proves | Status |
|---|---|---|---|
| 1 | Foundation: gp, math, B-splines | bit-identical numerics are achievable | ✅ |
| 2 | Curves, surfaces, topology | OCCT's object model ports cleanly to Rust | ✅ |
| 3 | Primitive solids + mass properties + projection, conversion, bounding boxes, analytic and 2D intersections | whole solids identical to OCCT | ✅ |
| 4 | Surface/surface and curve/surface intersection | the hardest numerics match | ✅ (occt-intss + occt-geomint + occt-extrema2 ICS, all 0 ulps) |
| 5 | Booleans (fuse, cut, common, section) | first product-level feature | ⬜ |
| 6 | Fillets/chamfers, offsets/shell, sweeps/lofts, draft | modelling features | ⬜ |
| 7 | Healing, meshing, hidden-line removal, checking, STEP | full pipeline | ⬜ |
| 8 | Shadow mode in Thrivima: run beside OCCT on real rebuilds, log differences | production evidence | ⬜ |

Equivalence target by layer: milestones 1–3 bit-identical. From milestone 4 on, results go through tolerance-driven
iterations and OCCT's own parallel loops (run the oracle single-threaded); expect "same topology, same geometry within
tolerance, same failures" and measure it with whole-shape comparison (counts, orientations, volumes/areas,
Hausdorff distance between faces, tolerances, history). Keep 0 ulps wherever it still holds.

## Remaining packages by layer (lines)

Layer 3 completion (running or next):
- TKTopAlgo: BRepLib 13,308 · BRepBuilderAPI 14,403 · BRepCheck 7,493 · BRepClass 1,928 · BRepClass3d 3,449 ·
  BRepTopAdaptor 2,155 · BRepExtrema 7,757 · BRepGProp 7,491 (running)
- TKBRep: BRepTools 11,856 (reader done; writer, Update, Clean, OuterWire...) · BRepAdaptor 1,399
- TKG3d/TKG2d: Adaptor3d 7,057 · Adaptor2d 1,731 (partly running)
- TKGeomBase: Extrema 22,745 · ProjLib 12,866 (running) · GeomLib 7,066 · Approx 10,346 · AppDef 10,639 ·
  AppParCurves 6,356
- TKGeomAlgo: GeomAPI 5,824 · IntCurveSurface 7,622

Layer 4, intersections (TKGeomAlgo):
- IntImp 1,583 · IntWalk 8,141 · IntPolyh 7,839 · IntPatch 42,569 · GeomInt 9,284 · IntCurveSurface 7,622

Layer 5, booleans (TKBO, TKBool):
- IntTools 18,316 · BOPDS 7,274 · BOPTools 8,003 · BOPAlgo 35,129 · BRepAlgoAPI 2,773 · BRepAlgo 4,580

Layer 6, features:
- Fillets (TKFillet): ChFiDS 5,868 · ChFiKPart 6,023 · BlendFunc 14,699 · BRepBlend 19,368 · ChFi3d 39,012 ·
  BRepFilletAPI 2,261
- Offsets (TKOffset): BRepOffset 30,800 · BRepOffsetAPI 7,823
- Sweeps/lofts: GeomFill 33,491 · BRepFill 33,983

Layer 7, pipeline:
- Healing (TKShHealing): ShapeAnalysis 19,106 · ShapeFix 31,836 · ShapeUpgrade 16,445
- Meshing: BRepMesh 18,010 · Hidden lines: HLRAlgo 6,386 · HLRBRep 26,169
- STEP/IGES (TKDE*): large; port last, or keep OCCT's reader and exchange .brep.

## Task cards (next, in order)

Each card is one agent's job. Use [TASK-TEMPLATE.md](TASK-TEMPLATE.md) for the brief. "Needs" lists crates that must
be done (STATUS.md) before starting.

### T1. occt-brepbuilder: BRepLib + BRepBuilderAPI + BRepTools writer
- Needs: occt-topo, occt-geom, occt-extrema (for SameParameter/BuildCurves3d projection), occt-convert.
- Port: BRepLib (BuildCurve(s)3d, SameParameter, SameRange, UpdateTolerances, OrientClosedSolid, EncodeRegularity,
  MakeEdge/Wire/Face/Shell/Solid), BRepBuilderAPI_* (MakeVertex/Edge/Edge2d/Polygon/Wire/Face/Shell/Solid, Transform,
  GTransform, Copy, Sewing later), BRepTools::Write (text format v3) so the port's shapes can be loaded by OCCT.
- Prove: oracle builds edges/wires/faces from random curves and surfaces, records fingerprints (like occt-prim's);
  round trip: port writes .brep → OCCT reads it and BRepCheck says valid, and vice versa.
- Hard cases: closed edges, seam edges, degenerated edges, tolerance growth in SameParameter, wires with gaps.

### T2. occt-classify: BRepClass, BRepClass3d, BRepTopAdaptor, IntCurveSurface (analytic parts)
- Needs: occt-int2d, occt-extrema, occt-intana, occt-bnd, occt-topo.
- Port: 2D point-in-face classification (BRepClass_FaceClassifier, FClassifier, Edge/FaceExplorer, Intersector),
  3D point-in-solid (BRepClass3d_SolidClassifier, SClassifier, SolidExplorer, Intersector3d), BRepTopAdaptor_FClass2d,
  IntCurveSurface for lines against analytic and B-spline surfaces.
- Prove: random points against primitives, boolean results and faces with holes; states (IN/OUT/ON) exact.
- Hard cases: points on edges/vertices, rays through edges, tolerance zones, faces with seams.

### T3. occt-check: BRepCheck
- Needs: occt-topo, occt-extrema, occt-classify (for some checks).
- Port the analyzer and every BRepCheck_Status for vertex/edge/wire/face/shell/solid.
- Prove: valid primitives and deliberately broken shapes (gaps, bad orientation, self-intersecting wires).
- Why: every later algorithm's results are judged by it.

### T4. occt-approx: GeomLib, Approx, AppDef, AppParCurves, GeomAPI (interpolate, points to B-spline)
- Needs: occt-math, occt-bspl, occt-geom.
- Port the approximation stack used by projection of curves on B-spline surfaces, intersections and sweeps.
- Hard cases: tangency constraints, parametrisation types, tolerance-driven degree/segment growth. Iterative: compare
  iteration counts.

### T5. occt-extrema-2: the rest of Extrema (curve/curve, curve/surface, surface/surface, GenExtPS/GenExtCC,
BRepExtrema distance)
- Needs: occt-extrema, occt-bnd, occt-approx (some paths).
- Hard cases: many solutions, parallel/coaxial configurations, B-spline grids (Extrema_GenExtPS sampling).

### T6. occt-intss: surface/surface intersection (IntImp, IntWalk, IntPolyh, IntPatch, GeomInt, GeomAPI_IntSS)
- Needs: occt-intana, occt-extrema-2, occt-approx, occt-bnd.
- The core of booleans and the hardest numerics. Port in this order: IntPatch analytic (ImpImpIntersection from
  IntAna), IntPatch_ImpPrmIntersection, IntWalk (marching), IntPolyh (initial points for parametric pairs),
  IntPatch_PrmPrmIntersection, GeomInt line approximation.
- Prove: random analytic pairs, B-spline pairs, tangent and nearly tangent cases. Compare line counts, types,
  vertex parameters, and points along walking lines (tolerance-based beyond the analytic part).

### T7. occt-bop: booleans (IntTools, BOPDS, BOPTools, BOPAlgo, BRepAlgoAPI)
- Needs: T1, T2, T3, T6, occt-bnd.
- Run OCCT single-threaded (BOPAlgo_Options::SetRunParallel(false)) in the oracle so it is deterministic.
- Order: IntTools (edge/edge, edge/face, face/face via T6), BOPDS data structure and interferences, BOPAlgo_PaveFiller,
  Builder/BOP/Section, BRepAlgoAPI_Fuse/Cut/Common/Section. Then history (Generated/Modified/Deleted): Thrivima's
  face naming depends on it.
- Prove: primitives in random placements (box-box, cylinder through box, sphere-cone...), coincident faces (the known
  OCCT weak spot: compare failure modes too), BRepCheck validity, volumes, face/edge counts, history maps.

### T8+. Features and pipeline
- Fillets (ChFi3d stack), offsets/shell (BRepOffset), sweeps/lofts (GeomFill, BRepFill), healing (ShapeFix),
  meshing (BRepMesh), hidden lines (HLRBRep). Each needs T6/T7 and its own card when the time comes.

### Side cards (any time)
- S1. Performance pass on finished crates: occt-gp elslib `#[inline]`, Trsf multiply; occt-bspl Bezier D1/D2 and
  surface paths; occt-geom offset B-spline surface D2 (no per-call allocation); occt-math Gauss 3×3 and SVD; occt-topo
  child-list locking (consider a frozen, lock-free child list after building). Keep goldens at 0 ulps.
- S2. Multi-seed goldens: rerun every oracle with 3 more seeds (don't commit them if large; keep a script) to catch
  rare branches.
- S3. Fill the "not ported" lists of finished crates (STATUS.md follow-ups) when a later layer needs them.
- S4. Whole-shape diff tool: given two .brep files (OCCT and port), report structural and geometric differences
  (counts, orientations, volumes/areas, per-face Hausdorff distance, tolerances). Needed from milestone 4 on.
- S5. Shadow-mode adapter for Thrivima (milestone 8, later): a separate process that receives the same feature
  operations as gc-occt, runs them in the port, and returns a diff. Must stay a separate LGPL component, dynamically
  linked or out of process, never in the browser.
