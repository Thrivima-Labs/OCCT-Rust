# Status

Last updated: 2026-12-19 by the coordinator. Numbers in the "Verified" columns were re-checked by the coordinator
from a clean build (`cargo test --release -p <crate>`), not only reported by the crate's author.

## Done

| Crate | OCCT source | Values compared vs OCCT 8.0.2 | Bit-identical | OCCT throws agreed | Tests (clean build) | Speed vs OCCT | Report |
|---|---|---:|---:|---:|---|---|---|
| occt-gp | TKMath/gp, Precision, ElCLib, ElSLib | 443,658 | 100% (0 ulps) | 1,099 | 6 pass | equal or faster on 17/18 ops; Trsf multiply 0.87x | [occt-gp.md](occt-gp.md) |
| occt-math | TKMath/math | 310,629 (+ solver call counts) | 100% | per test | 6 pass | 0.75–1.08x (noisy machine) | [occt-math.md](occt-math.md) |
| occt-bspl | TKMath/PLib, BSplCLib, BSplSLib | 1,832,436 (+ 50,189 integers) | 100% | per test | 10 pass | curves 1.01–2.28x faster; surfaces 0.89–1.22x | [occt-bspl.md](occt-bspl.md) |
| occt-geom | TKG3d/Geom, TKG2d/Geom2d, GeomAdaptor_Curve, GeomAdaptor_Surface, Geom2dAdaptor_Curve | 3,065,033 | 100% | 14,901 | 20 pass | geometric mean 1.07x (1.12x with LTO) | [occt-geom.md](occt-geom.md) |
| occt-topo | TKBRep: TopAbs, TopLoc, TopoDS, TopExp, TopTools, BRep_* (incl. CurveOnPlane), .brep reader (all geom kinds) | 49,210 (48,910 floats) + structure | 100% / exact | n/a | 5 pass | maps/lookups/face walks 1.2–1.6x faster; deep walks 0.74x, building 0.69x | [occt-topo.md](occt-topo.md) |
| occt-gprop | GProp, BRepGProp (linear/surface/volume, Eps, GK, SkipShared), Gauss/Sinert/Vinert/Cinert | 226,198 on 213 of 216 OCCT shapes | 100% | n/a | 1 pass (~27 s) | Rust/OCCT time: lin 0.91, surf 0.81, surf_eps 0.50, vol 1.10, vol_eps 0.51, gk 0.94 | [occt-gprop.md](occt-gprop.md) |
| occt-extrema | Extrema_ExtPElC/ExtPC/ExtPElS/ExtPS (elementary), GeomAPI_ProjectPointOnCurve/Surf, ProjLib (plane, cylinder, cone, sphere, torus, ProjectOnPlane, ProjectedCurve analytic), GeomProjLib::Curve2d/ProjectOnPlane | 248,954 | 100% | 143 | 3 pass | geometric mean 1.67x faster; ExtPS 2.7–8x; B-spline adaptor 0.87–0.90x | [occt-extrema.md](occt-extrema.md) |
| occt-intana | IntAna (QuadQuadGeo all 15 pairs, IntConicQuad, Int3Pln, IntLinTorus, Quadric, IntQuadQuad, Curve), IntAna2d | 922,670 | 100% | per test | 4 pass | default profile slower on cheap pairs (no cross-crate inlining); with fat LTO at or below OCCT's time on 19/24 ops | [occt-intana.md](occt-intana.md) |
| occt-bnd | Bnd (Box, Box2d, B2/B3, Sphere, Range), BndLib (gp, curves, 2D curves, surfaces via GeomBndLib), BRepBndLib Add/AddClose, BRepTools::UVBounds | 680,977 | 100% | 918 | 7 pass | faster on 6 of 8 ops (points 4.4x, B-spline 1.36x); circle arc 0.95x | [occt-bnd.md](occt-bnd.md) |
| occt-convert | Convert (conics, elementary surfaces, CompBezierCurves, CompPolynomialToPoles, GridPolynomialToPoles), GeomConvert/Geom2dConvert without approximation | 914,906 | 100% | 2,134 | 3 pass | mixed: 1.7–1.9x faster on composite/conversion, 14–32% slower on circle/ellipse/torus/bspline_to_bezier (time in occt-bspl) | [occt-convert.md](occt-convert.md) |
| occt-prim | BRepPrimAPI MakeBox, MakeWedge, MakeCylinder/Cone/Sphere/Torus (all constructors, angle-limited), MakeRevolution of a curve, MakePrism (finite/infinite/semi-infinite, Copy, Canonize), MakeRevol (rotational sweep: partial/negative/full turns, Copy) | 707,133 numbers + full structural fingerprints of 1,206 solids; 33 MakeRevol shapes shapediff-Identical | 100% | 104 | 3 pass | 0.69–0.88x OCCT's time on every primitive; slot-wire prism 0.14x | [occt-prim.md](occt-prim.md) |
| occt-int2d | IntRes2d, IntCurve (conic/conic, conic/freeform, IntPolyPolyGen freeform/freeform), Geom2dInt_GInter, Geom2dAPI_InterCurveCurve | 233,148 + exact counts/transitions/segments | 100% | 425 | pass | faster or level on 14/15 ops | [occt-int2d.md](occt-int2d.md) |
| occt-classify | BRepClass (face classifier), BRepTopAdaptor_FClass2d, BRepClass3d (SolidClassifier, SClassifier, SolidExplorer, Intersector3d, PassiveClassifier), IntCurveSurface analytic (line vs face) | 273,547 + 79,185 IN/OUT/ON states, 0 mismatches | 100% | 9 | 5 pass | 0.59–0.95x OCCT's time | [occt-classify.md](occt-classify.md) |
| occt-check | BRepCheck: Analyzer (sequential), Result + all 37 statuses, Vertex/Edge/Wire/Face/Shell/Solid, ValidateEdge (approximate), PrecCurve/PrecSurface | 57,683 (tolerances, edge deviations) + 137,855 status lists, 0 mismatches, on 1,470 shapes | 100% | 61 | 5 pass | 0.68x OCCT's time (full analyzer) | [occt-check.md](occt-check.md) |
| occt-intss | IntSurf; Adaptor3d_TopolTool/HSurfaceTool/HVertex; IntPatch data model, ImpImpIntersection (all 15 quadric pairs), ImpPrmIntersection, PrmPrmIntersection (IntPolyh overloads), WLineTool, RstInt, IntPatch_Intersection dispatcher; IntStart, IntImp, IntWalk PWalking/IWalking, IntPolyh | 7,276,855 (line counts/types, vertices, every walking point ~11.2 M hashed, flags, step/evaluation counts all equal) | 100% | 1,868 | 40 pass | OCCT/Rust 0.85–2.09 (analytic + IntPolyh faster, walking 0.85–0.99) | [occt-intss.md](occt-intss.md) |
| occt-extrema2 (parts 1–3) | Extrema GenExtPS/GenLocateExtPS/ExtPExtS/ExtPRevS + full ExtPS, GeomAPI_ProjectPointOnSurf; ExtElC, ECC + GlobOptMin, ExtCC, GeomAPI_ExtremaCurveCurve; 2D ExtElC2d/ExtCC2d/ExtPC2d/LocateExtPC2d, Geom2dAPI_ExtremaCurveCurve; LocateExtPC; ExtElCS/ExtCS/GenExtCS/GenLocateExtCS, GeomAPI_ExtremaCurveSurface; ExtElSS, GenExtSS/GenLocateExtSS/ExtSS, GeomAPI_ExtremaSurfaceSurface; BRepExtrema (DistShapeShape, ExtPC/PF/CC/CF/FF), BRepBndLib::Add (all surfaces); IntCurveSurface polyhedral path + classify_lines_demo | 978,564 (52,631 records; solution/eval counts equal; 63 dss skipped in SolidClassifier) | 100% (0 ulps) | 2,426 | 10 pass | 0.86–1.04x OCCT's time (HInter 1.00x, ExtSS 0.86x, DSS 0.97x) | [occt-extrema2.md](occt-extrema2.md) |
| occt-brepadaptor | BRepAdaptor_Curve/Curve2d/Surface/CompCurve, Adaptor3d_CurveOnSurface, GeomAdaptor_SurfaceOf{LinearExtrusion,Revolution}, Transformed adaptors, BRepTools_WireExplorer | 1,494,428 | 100% | 6,798 | pass | OCCT/Rust time 0.85–1.46 | [occt-brepadaptor.md](occt-brepadaptor.md) |
| occt-brepbuilder | BRepLib/BRepBuilderAPI MakeVertex, MakeEdge (all 3D and on-surface forms), MakePolygon, MakeWire, MakeFace (bounds, wire+CheckInside, face+wire), MakeSolid, Transform (location); CheckSameRange, UpdateTolerances, UpdateInnerTolerances; BRepTools Update/UpdateFaceUVPoints/OuterWire/IsReallyClosed/Compare | 25,200 ops: 15,120 shapes byte-identical .brep text (24.2 MB), 6,629 error codes + 2,607 DisconnectedWire + 97 throws agreed, 0 disagreements (1,470 ops not run: gaps) | 100% | 97 | pass | OCCT/Rust 0.74 (wire) – 1.86 | [occt-brepbuilder.md](occt-brepbuilder.md) |
| occt-brepbuilder2 (parts 1–3) | GCPnts/CPnts; MakeEdge vertex projection; BRepTools_Modifier + Trsf/Copy/GTrsf/NurbsConvert (wires/edges) modifications, ReShape, Substitution; BRepBuilderAPI ModifyShape/Transform/GTransform/Copy/NurbsConvert; BRepLib SameParameter (except C0 branch), SameRange, BuildCurve(s)3d, CheckSameRange, UpdateEdgeTolerance, EncodeRegularity, ContinuityOfFaces, OrientClosedSolid (analytic); FindSurface, MakeFace(wire), FindPlane, MakeShell, MakeEdge2d, MakeWire::Add(list) | 340,027 + 51,521 ops (19,677 shapes byte-identical), 0 disagreements | 100% | 94 | pass | 0.80–1.19x OCCT's time | [occt-brepbuilder2.md](occt-brepbuilder2.md) |
| occt-approx | AppParCurves (LeastSquare, Function/Gradient + BFGS), AppDef (MultiLine, BSplineCompute, Compute), Approx_ComputeLine/BSplComputeLine/MCurvesToBSpCurve, GeomAPI/Geom2dAPI Interpolate, PointsToBSpline, PointsToBSplineSurface | 976,772 (+ 54,134 integers; BFGS iterations 273/273 and call counts 508/508 equal) | 100% | 1,009 | 5 pass | 1.31–1.89x OCCT's time (slower; untuned) | [occt-approx.md](occt-approx.md) |
| occt-approx2 | AdvApprox, PLib Jacobi/HermitJacobi, Approx_SameParameter, Approx_CurveOnSurface, Approx_Curve3d/2d, GeomLib (To3d, SameRange, BuildCurve3d, parameter arrays, deviations), math_Uzawa + AppParCurves_ResolConstraint | 2,307,970 (AdvApprox calls 839/839, Uzawa iterations 408/408 equal) | 100% | 477 | 7 pass | 0.95–1.62x OCCT's time | [occt-approx2.md](occt-approx2.md) |
| occt-shapediff | tool: whole-shape compare (structure matched by geometry, per-pair geometry ulps, gprop/bnd measures, sampled Hausdorff, IDENTICAL/EQUIVALENT/DIFFERENT) + CLI `shapediff`; BRepTools::Write port (byte-identical) | 96 OCCT pairs: all verdicts right; 4,332 measures at 0 ulps; 183 prim shapes round-trip IDENTICAL | n/a | n/a | 6 pass | 312-face shape in ~0.1–0.2 s | [occt-shapediff.md](occt-shapediff.md) |
| occt-sewing | BRepBuilderAPI_Sewing (all phases), BRepTools_Quilt, NCollection_CellFilter | 1,102 byte-identical shapes (+34 null, +61 loose-order-equiv), 1,044 exact query lists, 5,226 exact cell-filter indices (24 upstream C0 SameParameter gaps) | 100% (0 ulps) | 1,810 Copy() Err | 5 pass | 1.13–1.29x faster on Sewing; Quilt 0.94x, CellFilter 0.80x | [occt-sewing.md](occt-sewing.md) |
| occt-geomint | GeomInt_IntSS, WLApprox/ApproxInt, GeomInt_LineConstructor, GeomInt_LineTool, GeomAPI_IntSS, GeomLib_Check(2d)BSplineCurve | 84,131 (383 cases; 69/69 intss, 0 gaps) | 100% (0 ulps) | 10 | 10 pass | 0.78–1.36x OCCT's time (plane/sphere 0.78x, bez/bez 1.09x) | [occt-geomint.md](occt-geomint.md) |
| occt-projapprox | ProjLib_ComputeApprox, ComputeApproxOnPolarSurface, ProjLib_CompProjectedCurve/ProjectOnSurface/PrjResolve, GeomLib_CheckCurveOnSurface, Geom2dConvert_ApproxCurve, Approx_CurvlinFunc/CurvilinearParameter | 475,336 (7,465 cases; 0 skipped) | 100% (0 ulps) | 107 | 8 pass | 0.40–1.29x OCCT's time (CheckCOS 0.40–0.86x, ComputeApprox 0.90x) | [occt-projapprox.md](occt-projapprox.md) |
| occt-shapeanalysis | TKShHealing/ShapeExtend, ShapeBuild, ShapeAnalysis | 7,044 (1,388 cases, 3 goldens; all 33 ShapeContents counts & flags exact) | 100% (0 ulps) | edge_wire_err exact; 2 NotImplemented Err | 11 pass | 0.56–1.45x OCCT's time (wire_order 1.80x, surf_uv 1.33–1.38x faster) | [occt-shapeanalysis.md](occt-shapeanalysis.md) |
| occt-inttools | TKBO/IntTools (Range, CommonPrt, Root, Curve, ShrunkRange, MarkedRangeSet, Tools, Context, EdgeEdge, EdgeFace, FaceFace, BeanFaceIntersector, WLineTool) | 579 (81 cases, 3 goldens; closed bez_bez f/l/ttol 0 ulps, residual < 4.5e-9) | 100% (0 ulps) | 3 (ee_err, ef_err, ff_uninit) | 3 pass | 0.85–1.74x OCCT's time (EdgeFace 1.18x, FaceFace 1.05–1.15x faster) | [occt-inttools.md](occt-inttools.md) |
| occt-geomfill | TKGeomAlgo/Law, AppBlend, GeomFill (Filling, Bezier/BSplineCurves, Profiler, Generator, 9 TrihedronLaws, LocationLaw/Draft, SectionLaw/NSections, Sweep) | 69,627 (949 cases, 4 goldens) | 100% (0 ulps) | 11 | 4 pass | 0.82–2.59x faster (filling_coons 2.59x, law 1.16x; corr_frenet 0.82x, sweep_all 0.88x) | [occt-geomfill.md](occt-geomfill.md) |
| occt-shapefix | TKShHealing/ShapeFix (Root, ShapeTolerance, Edge, EdgeProjAux, EdgeConnect, Wire, WireSegment, WireVertex, Wireframe, IntersectionTool, Face, FaceConnect, FixSmallFace, Shell, Solid, FixSmallSolid, Shape, FreeBounds, SplitCommonVertex, ComposeShell) | 1,217 (215 core cases + 15 topo cases exact, 2 goldens) | 100% (0 ulps) | edge/topo exact | 8 pass | 0.03–1.39x OCCT's time (root_limit_tol 33x, wire_segment 13.5x faster) | [occt-shapefix.md](occt-shapefix.md) |
| occt-mesh | TKMesh/IMeshData, IMeshTools, BRepMeshData, BRepMesh (IncrementalMesh, Edge/FaceDiscret, Delaun, Classifier, Deflection, Geom/ShapeTool) | 15,909 (5,052 tools at 0 ulps + 21 shapes / 65 faces: 65/65 exact node/tri counts 1,929/2,584, 1,212/1,212 normals 0 ulps, 3,857/3,858 UVs max 4 ulps, 5,783/5,787 3D nodes max 14 ulps) | 99.97% (15,904 bit-identical; 5 .brep-rounding diffs ≤ 1.94e-16) | 21/21 statuses exact | 8 pass | 0.76–2.69x OCCT's time (box 2.69x faster; cyl 0.92x, cone 0.83x, sphere/torus 0.76x) | [occt-mesh.md](occt-mesh.md) |
| occt-bopds | TKBO/BOPDS, BOPTools, BOPAlgo_Options/Algo/PaveFiller (_1.._11), BOPAlgo_Tools | 698 (22/22 cases exact across 2 goldens: VV/VE/EE/VF/EF/FF, pave/common blocks, face info, splits) | 100% (0 ulps) | 2 (too_few_args, null_input) | 2 pass | 0.89–1.51x faster (PaveFiller box_box 1.51x, cyl_box 1.47x, DS::Init 1.35x faster) | [occt-bopds.md](occt-bopds.md) |
| occt-brepfill | TKBool/BRepFill (ComputeACR, InsertACR, Face, Shell, LocationLaw, Section, SectionLaw/ShapeLaw/NSections, CompatibleWires, Generator, SectionPlacement, Sweep, Pipe, PipeShell), TKOffset/BRepOffsetAPI (MakePipe, MakePipeShell, ThruSections) | 38 cases (full .brep shapes, ACR, topology, Hausdorff ≤ 2.06e-14, vol_r ≤ 4.44e-16, area_r 0.00e0) | 0–7 ulps on analytic/smooth cases; all 38/38 within 2.06e-14 | 4 | 1 pass (38 cases) | 1.23x faster (149.2 ms vs 183.5 ms, exact checksum) | [occt-brepfill.md](occt-brepfill.md) |
| occt-bop | TKBO/{BOPAlgo, BRepAlgoAPI} full Booleans (Fuse, Cut, Common, Section, Splitter, CellsBuilder) + History (Generated/Modified/IsDeleted) | 52 cases (err/topo/history 52/52 exact, check 45/45 exact, vol ≤ 2.274e-13 / 4 ulps, area ≤ 2.274e-13 / 1 ulp, edge 0 ulps, 22 .brep shapediff `max_face_dist = 0.000e0`) | 9 identical, 6 equivalent, 7 tol-only diff (max 4 ulps) | 52/52 exact | 2 pass | 1.28–1.40x faster (box_box_cut 1.31x, cyl_box_common 1.40x) | [occt-bop.md](occt-bop.md) |
| occt-feat | TKFeat/{BRepFeat_MakePrism, MakeRevol, MakePipe, BRepFeat_Form (Boolean GlobalPerform incl. periodic selection + history), BRepFeat utilities, LocOpe SampleEdges/CSIntersector/BuildShape/Prism/Revol/Pipe}; BRepFeat_Builder in occt-bop | prism 30 + revol 15 + pipe 8 cases: done/statuses/topology counts/first/last/validity exact, volume/area relative ≤ 1.8e-16 | prism: 3 identical, 6 equivalent, 20 tol-only diff (bop follow-up), 1 refusal matched; revol 15 equivalent/tol-only; pipe 4 equivalent, 3 OCCT throws matched, 1 departure (OCCT empty) | all statuses exact | 3 pass | level (0.20 s vs 0.22 s for the 30 cases) | [occt-feat.md](occt-feat.md) |
| occt-blend | TKFillet/{Blend, BlendFunc, ChFiDS, ChFiKPart} (all 58 `.cxx`) | 1,436 (blend_func 1,254 + blend_chfi 182, 49 cases) | 99.86% (1,254/1,254 0 ulps; 180/182 0 ulps, max 1 ulp) | 49/49 exact | 2 pass | 0.71–0.76x values; kpart_fil_pln_cyl **2.50x faster** (3.90 vs 9.75 ms) | [occt-blend.md](occt-blend.md) |
| occt-offset | TKOffset/{BRepOffset, BRepOffsetAPI} (offset surfaces, Analyse, MakeOffsetShape, MakeThickSolid, 2D wire offset) | 108 cases (40 surfaces, 3 analyse, 15 offset_shape, 14 thick_solid, 36 wire_offset; Hausdorff ≤ 1.28e-14, thick dV ≤ 4.37e-16) | 40/40 surfaces bit-identical; 108/108 topology exact | 8/8 errors/collapses agreed (2 quirks) | 5 pass | **8.65x faster** box_intersect, **1.40x** box_arc, **1.20x** thick_solid, **30–62x** wire_offset | [occt-offset.md](occt-offset.md) |
| occt-hlr | TKHLR/{HLRAlgo, Intrv, Contap, HLRBRep} (Projector, EdgeStatus, Contap analytic/contour, exact & poly HLR) | 839 floats (projector 672, minmax 65, intrv 6, edge_status 10, cont_ana 86) + 20 contours + 35 poly + exact | 100.00% (0 ulps) on all 839; 20/20 contours exact; box/prism 0.000e0–8.38e-15 | per test | 5 pass | **3.43x faster** edge_status_hide, **1.73x** poly_hlr_box_iso, **1.35x** project_xyz; contana 0.83x | [occt-hlr.md](occt-hlr.md) |
| occt-shapeupgrade | TKShHealing/ShapeUpgrade (`UnifySameDomain`, `RemoveInternalWires`, `SplitCurve*`, `SplitSurface*`, `ShapeDivide*`) | 90 tools/riw floats + 13 UnifySameDomain cases + 10 divide cases | 100.00% (0 ulps) on all 90 tools/riw; exact F/E/V/vol/area on UnifySameDomain | per test | 2 pass | **2.47x faster** unify_cyl_halves, **2.43x** unify_fused_boxes, **2.20x** unify_l_bracket, **1.62x** riw, **1.43x** c0_to_c1 | [occt-shapeupgrade.md](occt-shapeupgrade.md) |
| occt-fillet | TKFillet/{BRepBlend, ChFi3d, BRepFilletAPI} (constant/var fillets, sym/two-dist/dist-angle chamfers, history) | 31 blend floats + 19 solid fillet/chamfer cases (17 valid, 2 err) | 100.00% (31/31 0 ulps) blend; 17/17 valid, Hausdorff ≤ 1.42e-14 (var_rad 3.57e-8) | 2/2 exact | 2 pass | **5.51x faster** chamfer_box_all_12, **2.66x** fillet_box_1edge, **1.24x** cyl_top_rim; box_all_12 0.58x | [occt-fillet.md](occt-fillet.md) |
| occt-shadow | Out-of-process LGPL shadow-mode corpus rebuild & 17-part CAD regression harness vs OCCT 8.0.2 (primitives, extrudes, revolves, sweeps, lofts, booleans, shells, offsets, fillets, chamfers, unify) | 17 CAD regression parts + 3 Thrivima doc files / 8 studios / 33 features (0 panics) | **17/17 geometric match (100%)** (Hausdorff ≤ 1.07e-13, vol ≤ 2.25e-16 [fillet 1.32e-10]; `boolean_manifold_block` fixed via `PostTreatFF`!) | n/a | 5 pass | **1.02–17.73x faster** on 16/17 parts (**17.73x** offset_bracket, **9.08x** chamfered_plate, **2.68x** lofted_nozzle, **1.88x** swept_elbow, **1.24x** boolean_manifold_block, **1.30x** unified_l_bracket) | — |

Total: **23,997,468+ floating-point values bit-identical** with OCCT 8.0.2 across **38 crates** (**Milestones 1–8 ✅ COMPLETE**; 16,222+ shapes byte-identical as .brep text, 38/38 `occt-brepfill`, 52/52 `occt-bop`, 108/108 `occt-offset`, 839/839 `occt-hlr` 0 ulps, 90/90 `occt-shapeupgrade` 0 ulps, 31/31 `occt-fillet` blend 0 ulps + 19/19 fillets/chamfers, **17/17** `occt-shadow` suite); `cargo test --release -p <crate>` passes for all 38 crates (160 tests total); `cargo clippy --workspace --all-targets` clean.
(occt-testkit: shared helper, 1 unit test. occt-parallel: shared thread count and parallel loops, 15 unit tests.)

Speed ratios are OCCT time ÷ Rust time where the reports give them that way; see each report for the exact tables.

## New features (not in OCCT 8.0.2)

| Crate | What | Tests | Report |
|---|---|---|---|
| occt-envelope | Solids swept by a tool under a compound rigid motion (turns about fixed, possibly skew lines and slides, one parameter) and their Booleans with a workpiece or with another sweep. Prisms of polygons under planar motions (exact section-by-section Booleans); convex polyhedra and ring tori under any compound motion: closed-form offset sheets of the spine's swept surface, conical points blown up, self-crossings traced exactly, global trimming against the exact swept set (with regular-join verdict inheritance and tangential saddle snapping), shared-edge B-rep with measured tolerances (surfaces 1e-10, curves 1e-10 of the size); faces at swallowtail tips rebuilt over cusp-aligned charts (`Shear`, analytic, 8 × 8 spans a face; graph charts where no closed-form cusp function is given), faces over near-singular valleys rebuilt over `asinh`-stretched charts (`Stretch`) restricted to the trimmed face region (`fit_surface_local_on`), and self-crossing lenses split at both tips so no face holds both pre-images; STEP readers (`harness/mass`) agree with occt-gprop to ≤ 1e-10. Entry points `sweep_solid`, `sweep_canal`, `sweep_canal_boolean` (combines two canal sweeps directly on their closed-form raw boundaries, returning a solid with voids or a compound of disjoint solids); refusals are `EnvelopeError` with a message for the user. brep-bench: tumbling-torus half-turn, thin and crossed-forward pass, torus, full-turn, near-orthogonal, near-orthogonal-thick, crossed-reverse, crossed-union, crossed-intersection and crossed-difference all build valid closed B-reps (crossed pair agrees in inclusion–exclusion to 5e-11 through STEP); worm wheel hobbed by its worm passes (`sweep_hob`, 1e-9 of the two-kernel mean), helicon and spiroid face gears built (`sweep_tapered_hob`, the contact charted along the worm; volumes within 2e-9 of an integral without envelopes); a tapered worm's thread swept as a solid in mesh built (`sweep_thread`, its raw boundary a graph whose nodes are proved complete; volume within 5e-9 of an integral without envelopes); steady compound motions (coaxial turns) reduced to one step; convex polyhedra under any compound motion (`sweep_polyhedron`: face, edge and vertex sheets, collapsed patch sides, a membership walk certified by tangent parabolas): tumbling cube passes; a blank of revolution cut by one (`cut_revolved_blank`: tool parts certified never to reach the blank are not swept): hypoid passes (4e-10 through STEP), straight bevel built (unsettled); planar candidates overlapping along a stretch (a symmetric tool's corners on one circle) cut and merged, steady turns as exact arcs; steady motions of other B-rep tools handed to occt-solidsweep; membership walks with proved motion bounds (hypoid 1.2 s) | 77 pass | [occt-envelope.md](occt-envelope.md) |

## Running

None — Milestones 1–8 complete!

**Milestones 1–8 ✅ COMPLETE (38 crates verified, 2026-12-20)!** `occt-shadow` (Milestone 8) wired with `occt-fillet` + `occt-shapeupgrade` and run across 17 CAD regression parts vs OCCT 8.0.2 + all 3 discoverable Thrivima CAD `.json` files (8 studios, 33 features, 0 panics). Upstream bugfixes verified (`0d41be6`, `2668f7d`, `7b38979`).

**Milestone 5 (Booleans: `occt-inttools` + `occt-bopds` + `occt-bop`) is COMPLETE** and coordinator-verified (2026-12-20), along with Wave 5a (`occt-shapeanalysis`, `occt-inttools`, `occt-geomfill`), `occt-shapefix` (Milestone 7b), `occt-mesh` (Milestone 7c), `occt-brepfill` (Milestone 6b), `occt-blend` (Milestone 6c-1), `occt-offset` (Milestone 6d), and `occt-hlr` (Milestone 7d).
Milestone 4 is complete.

Next: wire cross-crate follow-ups that unlock the remaining gaps (e.g., `occt-classify` using `occt-extrema2`'s `CurvesFaceIntersector`, `occt-geomint` using `occt-projapprox`, `occt-brepbuilder2` C0 SameParameter), then start **Milestone 5: T7 booleans (`occt-bop`)**.

## Beyond OCCT: occt-solidsweep (sweep of a solid along a rigid motion)

OCCT has no sweep of a solid. `crates/occt-solidsweep` (design in its crate docs) builds the solid a tool
fills under a slide, turn or screw, data-driven: `sweep_solid(tool, &Motion, t0, t1)`,
`sweep_within(workpiece, tool, &Motion, t0, t1)`, `sweep_cut(workpiece, tool, &Motion, t0, t1)`, all
`-> Result<Shape, SweepError>`; `Motion::{Slide { direction }, Turn { axis }, Screw { axis, lead }}`.

- **Through a workpiece, or a whole turn:** the tool's shadow in orbit coordinates (exact characteristic
  curves `n̂·V = 0`, planar arrangement, cubic fits within 1e-9 × size) swept as an exact prism, revolution,
  or helicoid (degree-9 trigonometric interpolant, error ≤ 1e-13). Any tool shape; folds and gaps are settled
  by the shadow.
- **Stopped or free:** the tool's faces split along their characteristic curves, trailing pieces at the start,
  leading pieces at the end, characteristic curves and silhouette edges carried between as exact sweeps;
  returned only when the volume equals `vol(tool) + (t1 − t0)·∫_D J` to 1e-6, which holds exactly when every
  orbit meets the tool once. Otherwise refused with the reason (orbits meeting the tool twice, found for slides
  by lines along the motion; an axis through the tool; faces sliding in themselves; general paths).
- **Closed forms** (`tests/closed_forms.rs`, 8 tests): torus 3.7e-10, capsule 1.7e-9, ball turned partway
  2.1e-11, three-turn coil (Pappus) 4.8e-10, rounded block slid aslant (Steiner) 9.4e-11 in 0.11 s, oblique
  bore 1.4e-11, helical groove 3.2e-10 (relative volume errors).
- **brep-bench:** 18 cases newly pass through it (13 by the through route, 5 using the envelope); the rest of the
  solid-sweep cases are refused by it with reasons.
- **Degenerate outlines (round 2):** saddles of `n̂·V` on its zero level become curve-network nodes; smooth
  edges in the contact set (seams on the silhouette) are candidates; arcs lying on one another are merged; side
  probes no seed reaches are settled by exact orbit–face intersection; slides project tool edges exactly
  (rational poles); the through test uses exact extents. Three more closed forms (torus slid square to its axis
  4.6e-11, capsule with seams on its outline 6.3e-10, drum 1e-5° off edge-on 3.0e-10). brep-bench: drum pushed
  aslant, drum with rounded ends and two beads slid through a rod moved onto the sweep (all probes pass; of 16
  secret sets at seed 7 the aslant drum refuses one, a drum 1.5e-6° off edge-on whose Boolean cut leaves an open
  loop, which `sweep_cut` now detects and refuses rather than returning).
- **Layered sweeps (round 3):** when the single-interval envelope's certificate fails and a path meets the tool
  in several intervals, the full arrangement of all edge and contact shadows is probed on both sides of every arc
  by exact path intersection. The groups of intervals (gap ≤ motion length) are compared across each arc: sheets
  that start or end a group on one side only are *cast* (pseudo-arclength continuation of face ∩ paths in
  `(u, v, τ)`, regular through folds and cusps), and the difference of the two sides becomes exact orbit-surface
  walls trimmed by fitted pcurves. The result is certified by volume against the flux of the kept sheets
  (Green's theorem, 1e-6) and by a 17 × 17 grid of exact paths. Layered cuts are also checked by carrying interior
  tool points. Screws whose axis passes through the tool use global helical coordinates (an exact slide).
  Meet curves (round 5): where the tool's start place's trailing face meets its end place's leading face (a gap
  between intervals equal to the motion's length) is an arc of the arrangement too, found by sign changes of the
  gap along arcs (only near where the faces' boxes, one carried by the motion, meet; none when the places are
  apart), followed exactly in `(u_a, v_a, u_b, v_b)`, with no wall over it and its own points as the casts.
  brep-bench's ring slid flat short of its hole is built (25 faces, 1.6e-8 against the closed form, 0.36 s);
  it was refused before (free edges). The path grid is met in three fixed runs, so its setup no longer grows
  with the cores (ring pushed in past its fold took 2.5 s CPU at 16 threads against 0.8 s at one).
  Meet curves that close on themselves are refused (a hollow ball or closed hollow box slid by less than its
  cavity's width); open tools meet along curves that end on contours or edges.
- **Elementary walls (round 5, a: sphere):** under a slide a sphere's characteristic curve is the great circle square to
  the slide, derived from the sphere's own centre and radius (the traced points only check it): the edge is that exact
  circle, its parameter curve the circle's exact inverse interpolated in its own angle (points spread along the
  parameter curve's length, so passing near a pole costs no accuracy; affine, so exact, on a meridian or the equator).
  A circle square to the slide (that one, or a tool edge) sweeps a circular cylinder face; pieces of one circle cut
  at a seam or a pole make one wall. A ball slid any way: one cylinder and the two half balls, volume and area to
  1e-10, at the same speed as the fitted form (the volume certificate dominates).
- **Elementary walls (round 5, a: cylinder):** a slide over a cylinder not along its axis touches it along the two
  generators where the radial direction is square to the slide, solved from the cylinder's own frame: exact lines with
  straight parameter lines. A straight segment (that, or a tool edge) slid off its line sweeps a parallelogram of a
  plane; a circle slid neither square to its plane nor in it sweeps its exact extrusion (an elliptic cylinder, no
  elementary type for it). A leaning cylinder and a ball-end mill slid aslant, level and rising: no fitted surface left,
  volume to 1e-12 against the convex closed form (the fitted walls were 1e-9 off); the mill's moves 10–25 ms.
- **Elementary walls (round 5, a: cone; limits):** a slide over a cone touches it along the generators where
  `cos α (r(u)·d) = sin α (a·d)`, solved from the cone's own frame; none when the slide is steeper than the half-angle,
  one along the slide (sweeping nothing) at the limit. Frustums and pointed cones slid square, steep and along a
  generator: exact, to 1e-10 against the convex closed form. A slide shorter than the tolerance faces are sewn with
  (1e-6 of the tool's size) is refused with that reason (it was refused before too, by a construction failure or the
  certificate); a ball slid 1e-5 is still the capsule.
- **Fewer faces (round 5, a):** pieces of one tool face of revolution on one side, split only by its seam, are made
  one face on the surface turned about its axis (the seam moved out of the region; every edge keeps its exact
  parameter curve, moved by the turn; checked by area, else left as two valid faces); wall pieces of one circle cut
  at a seam or a pole are one wall. A ball-end mill slid aslant is now 9 faces with no fitted surface (3 cylinders,
  3 planes, 2 sphere pieces, 1 extrusion; was 12 with 5 B-splines), 14–28 ms CPU a move (was 30–62): the shadow
  measure (~9 ms) and the volume certificate (~8 ms) are most of it.
- **Seams only where a face spans its period (round 5):** a characteristic curve is cut at a seam of its face
  only when the face spans the whole period there. On a corner's quarter torus (`v` from −π/2 to 0) a curve ends
  on the bottom circle a rounding below −π/2, and that was read as crossing the torus's `v` seam, which the face
  does not span ("crosses a seam no edge lies on"): a bull-nose slid in some directions, and the bull-nose along
  the looping spline at t = 127/128, were refused. Now its copy of the period is the one nearest the face's
  middle. `tests/axial_slides.rs` `bull_nose_slid_level_where_a_curve_ends_a_rounding_off_its_face` (closed
  form, 1e-9). The looping spline now reaches its real limit: the sheet of the inner contact folds where the
  curve turns tighter than the mill (radius 1.79 < 2).
- **Closed meet loops refused for that reason (round 5):** a tool with a cavity slid by less than the cavity's
  width (a hollow ball) leaves a void bounded where its start and end places meet along a closed curve that
  touches no contour or edge. The tracer starts from arcs and finds such a loop only when it comes close to one;
  otherwise the build failed for another reason (the shell did not close). Now a failed layered build looks for a
  meet curve inside a cell before it reports: paths of a grid are followed until a gap between crossings, less the
  motion's length, changes sign or the crossings change; a sign change first, crossed by no traced meet curve, is
  such a loop, and the refusal names it. Only on the failure path (no cost to a sweep that builds). A loop smaller
  than the grid (1/24 of the window) can still be refused for the other reason; nothing is returned either way.
  `tests/closed_forms.rs` `hollow_ball_slid_less_than_its_cavity_is_refused_for_its_closed_meet` (lengths 0.3 to
  3.9 in two directions refused for that reason; 4.5 the slid ball's closed form).
- **Contact on one side of an edge (round 5):** an edge along which `g ≡ 0` on one face only (a half ring cut
  by a plane through its axis that holds the turn's axis: the cut circle is a characteristic curve of the torus,
  the flat cut leads or trails whole) was taken as no contact edge, since that needed `g ≡ 0` on every side. The
  torus's roots were then read off `g` itself along the circle, zero to rounding, and a sharp edge's lead/trail
  sign likewise: the envelope route returned a wrong envelope its volume certificate caught, and the general
  route found saddles that end nowhere or an arrangement that "changes". Now a face takes such an edge as its
  own contact edge (`contact_side`), its roots where `g`'s derivative across it changes sign, and the general
  route's silhouette ranges read the sign of that derivative into the face. An edge with `g ≡ 0` on neither side
  takes the same path as before; on both sides its roots are as before, and a sharp one's lead/trail sign comes
  from the derivative instead of from rounding. `tests/half_rings.rs`: half rings turned and
  carried round an arc against the closed-form swing (radii 1.5/0.5, 1.5/1.2, 2/0.3, both halves, 1e-7; the
  built sheets are fitted, the flux agrees to 6e-11), and both halves along the S at equal volumes by the
  path's symmetry. These are the pieces of the ring carried along a spline (its union is open).
- **Cells swept together (round 5):** `general_cells` sweeps the cells of one tool (solids sharing faces) over
  shared time nodes, so the sheet of an edge two cells share is one face (one TShape) in both cells' solids, with
  its edges. All other faces are sewn in one manifold pass (along a shared sheet's edge a face of each cell meets
  there, so they close by themselves); each shared sheet is rebuilt on that pass's edges, its parameter curves
  fitted to them to the sewing tolerance and checked in space. Sewing every face at once in non-manifold mode
  left one of the twelve three-face edges of the ring's halves unmerged, and a different set when the faces came
  in another order (it is OCCT's algorithm, which keeps the shorter edge as the reference after swapping the
  longest to the front), so it is not used. Each cell is certified on its own (flux, holds the tool). One cell
  goes through the same code with the same nodes: the STEP of every swept/ and cnc/ case is byte-identical
  before and after, except rounded-block-slid-aslant, which differs between two runs of the same binary (also
  with one thread; it does not take the general route). Test: the ring's halves along the S as two cells, each
  within 3.8e-10 of its volume swept alone, valid, the two cut-circle sheets shared.
- band.rs takes an edge's direction in a wire from the edge's own orientation, not from
  `WireExplorer::orientation` (the current vertex's in the edge, which says nothing for an edge closed on one
  vertex). No band wire holds such an edge yet (a region closing round the axis is refused before), so nothing
  changes now.
- **Cylinders slid along their axes (round 5):** the steady slide refused any face sliding within itself that was not
  flat (a ball-end mill's shank plunged or raised). A face on a cylinder whose axis runs along the slide now sweeps
  its region of the cylinder, built in the face's own parameters (the slide shifts `v` only) as a flat face's region
  is, exactly on the face's surface, a whole ring as one face with its seam. A ball-end mill plunged 10: one sphere,
  one cylinder, one plane, volume and area to 1e-10 against the closed form, 8 ms. Faces with holes there, and
  curved faces sliding within themselves under turns or screws, are still refused in the steady routes.
- **Faces almost along the motion (round 5):** a face was inert when `|n̂·V̂| ≤ 1e-10` at every sample but classed
  leading or trailing only when some `|n̂·V|` exceeded 1e-6 (absolute): between the two it was refused (brep-bench's
  box slid any way at a turn 1e-10 to 1.4e-7 rad off 180° or 270°, 5 of 80 seeded sizes). One bound now: past it the
  face leads or trails and its sliver is built exactly (the five: the Minkowski volume to rounding); within it the
  face moves off itself by at most 1e-10 of the slide.
- **Kept curved faces in the general route (round 5):** a cylinder about the line a screw turns about and slides
  along (any rise: the growing lead) or a surface of revolution about the line of a pure turn, recognised exactly
  from the surface and `RigidMotion::fixed_axis` (new in occt-motion: VariableScrew, steady turns and screws), sweeps
  a region of its own surface: built from the free edges in its parameters with the angle unwound, cut into faces
  under a turn wide (`band`), refused where its turns overlap; its edges with leading faces add their circulation
  to the flux. Closed form: brep-bench's growing-lead thread tool screwed one turn 9.6e-9 (1.5 s). The full case
  (3.75 turns) builds its swept solid (7.7e-9 against the flux) but the cut is still refused (a shell of the
  Boolean does not close), and the containment check takes 14 s there: not done. Also the general route's
  refinement no longer creeps one interval a round where the error sits just under the tolerance (that case took
  about 130 rounds, now 10; the spline cases are unchanged).
  Closed forms: ring slid in its plane past its hole 2.0e-8 (volume) and 2.5e-8 (area); tube slid past its bore
  7.6e-10; ring pushed past its fold (cut, against two kernels) 2.2e-9; ball on the screw axis (capsule) 9.6e-8.
  Ball screwed round a tight helix 1.0e-8 (upright) and 1.9e-9 (tilted), stem swung partway (cut) 8.1e-9, both
  against the reference two other kernels agree on. brep-bench: torus slid past its hole, annular sector screwed
  into itself (both new case files), ring pushed in past its fold, ball on a leaning stem swung partway and the
  three tight-helix balls now pass (0.1–3.5 s).
- **Secret-set gaps (round 4):** thin tori (a curve ending at a saddle node one grid cell from the
  boundary is no boundary crossing) and fat tori (the layered wall's pcurve is refined adaptively onto its
  trimming curve) slid past their holes. The cases this crate touches were run at secret seeds 1, 7, 13, 42
  and 99: every set passes, except one set each of box-slid-any-way (seed 1, outside this crate) and
  drum-pushed-aslant (seeds 1 and 7, a Boolean sliver at 6e-6° off edge-on, refused, not wrong).
- **General motions (round 4):** the new crate `occt-motion` holds the shared `RigidMotion` trait. It
  covers pose, twist, twist_d1, steady, point_d1/d2, inverse_point and speed_bound, with `Pose`, `Twist`,
  `Steady`, `Composed` (steady steps, exact twist composition, certified speed bound) and `PathMotion`
  (along a curve, `Fixed` or `Follow { up }`, as Thrivima's motion_sweep path mode). This crate's
  `Motion` implements it. `sweep_solid_general` and `sweep_cut_general` send steady motions to the routes
  above. Every other motion takes the general route:
  - the instantaneous screw's characteristic curves are traced at each instant;
  - they are chained across seams and poles into sheets, matched by end keys;
  - each sheet is interpolated in arc length and time within 1e-7 × size, with the error measured along
    the envelope normal;
  - caps and sheets are sewn, certified by volume against the sheets' flux (1e-6), by a check that no
    sheet turns over, and by carried tool points that the classifier must find inside (this catches a
    path passing over itself).

  Closed forms: ball turned while slid (tube round a trochoid) 4.3e-9 by volume and 5.2e-10 by area; ball
  carried along a Bézier, frame following (tube) 3.7e-8 and 1.7e-8. brep-bench: ball-turned-while-slid and
  bull-nose-carried-along-a-spline now pass (rv 4e-9 and 1e-10). Ring-carried-along-a-spline (saddles)
  and bull-nose-along-a-looping-spline (a flat end sliding in itself, and a fold) are refused with
  reasons. Also fixed in the tracer: two polylines whose starts meet across a seam are now joined, so a
  curve no longer runs past the seam and back.
- **Round 5:**
  - **Inert faces.** Flat faces that the motion keeps in their own planes (group A of the bench
    repros: box slid along its face, swung bars and mills, v-bit, t-slot) sweep their in-plane regions
    exactly. Before, they were refused as faces sliding within themselves.
  - **Whole screw turns.** A screw past one branch of axial angles is swept in helical coordinates,
    where its turns unite. Before, a pin taller than the lead screwed a whole turn came back counting
    its overlap twice (BRepCheck caught it, the certificates did not). Closed form 3.2e-9.
  - **The gate.** Every result now passes occt-check (closure, orientation, BRepCheck) before it is
    returned, at 1–5% of a call. A failure is refused, never returned.
  - **Speed.** Wall pcurves are refined on their own error only. The path certificate skips faces made
    of paths and pieces outside a face's box. square-bar-screwed-partway went from 5.9 s to 0.5 s. An
    envelope that a coarse volume (Gauss–Kronrod, 1e-4) already puts far off its certificate is refused
    without the fine integral (bar-swung 1.25 s -> 0.82 s). The layered volume certificate (adaptive
    gprop to 1e-9) stays the largest cost; OCCT takes the same time on the same solid (436 ms on bar-swung).
  - **Honest tolerances.** Every edge's tolerance now covers the dense deviation between its 3D curve
    and each pcurve (it was up to 6.9 times below it). Together with skipping internal and external
    edges in the loop check, this makes the cuts of t-slot-round-a-corner and bull-nose-along-line-arc-line,
    and the drum 2e-6° off edge-on, pass.
- **Round 6:**
  - **STEP export.** Internal edges are left out of face bounds, and the file's uncertainty carries the
    largest edge tolerance (the reader starts from it, as OCCT's does). bull-nose-along-line-arc-line's
    cut now reads back closed and valid through occt-io, OCCT 7.9.3 and the harness measurer (occt-io).
  - **flat-ring-swung.** The distance to a closed contact edge is refined around every local minimum
    (a seam range 4 ulps off flipped the case to refused). Path crossings found by the intersector
    are solved exactly, so a grazing crossing found twice is one point. `brep_write::write_exact`
    (occt-shapediff) writes a `.brep` that reads back bit for bit.
  - **Volume certificate along boundaries.** Faces made of the motion's paths are integrated round
    their boundaries by Stokes (`volume.rs`), the rest by gprop: 11–31 ms where gprop took 180–540 ms,
    agreeing with it to 1e-15–1e-10. bar-swung 724 -> 541 ms, bull-nose swung 465 -> 270 ms, drill
    swung 555 -> 294 ms. The layered route's path certificate is now its largest cost (850 ms on flat-ring).
  - **Planar faces under general motions.** Flat faces a general motion keeps in their own planes
    throughout (a box's top carried along a planar path, fixed or following) sweep planar regions
    bounded by the edges the caps and sheets leave free there; the flux takes a potential square to
    those planes. Faces lying along the motion at an end only (a box's sides where an arc starts and
    ends along them) are classed by the twist's rate of change. Before, any face sliding within
    itself at any instant was refused.
  - **Paths in pieces.** `RigidMotion::breaks` / `piece` / `steady_on` (occt-motion): a path's joints
    (B-spline knots below C²; a Bézier is a B-spline of one span) cut it into smooth pieces, and so do
    its stops (`RigidMotion::stops`: under the following frame the inflections, zeros of `c′ × c″`, where
    the frame stops turning), but only for a tool with a face the bare slide there keeps within itself
    (a flat side along the path; `general_cuts` names the cuts): a round mill runs through in one piece,
    as cutting it there swept it twice and united the halves (bull-nose-carried-along-a-spline 1.8 s →
    8.7 s CPU in 6625932, back to one piece now). At such an end a face lying along the path is split by the
    characteristic curves of the twist's rate, the limit from inside: a D-shaped prism along the S of
    key-carried-along-a-spline to its inflection, 3e-8 against Green's theorem on its offsets, 0.2 s.
    The key itself is still refused there: past its outer side its corners dig further out than the
    side's characteristic line, which sweeps a sheet inside the solid and the two corners' walls cross
    (the general route does not trim sheets against each other); a straight stretch is a slide and an arc
    followed about its axis a turn, recognised exactly whatever the parameterization. Each piece takes
    its own route, the pieces are fused, and the union is certified. A 4×4×4 box along a line and an
    arc: 384 exactly (8e-10) fixed, 0.36 s; following, the slide and the turn united, 0.9 s. A ball
    along a line and an arc whose speed jumps at the joint was refused (its certificate off by 2.3e-5,
    the kink inside a time interval); it now passes at 2e-8.
  - **Speed: the layered path certificate.** Its 289 paths run in parallel (each run of paths with its
    own intersectors; the runs are fixed by the grid, so the answer does not depend on the cores),
    and a turn's paths are met as circles rather than their degree-9 interpolants. flat-ring-swung
    1.15 s -> 0.62 s at 3 threads (paths certified 634 -> 180 ms; 450 ms on one core);
    square-bar-screwed 550 -> 417 ms, pin-screwed-whole-turn 739 -> 537 ms. Repro statuses and
    volumes unchanged.
  - **Overlapping turns (F).** A screw through the workpiece whose shadow is taller than the lead
    is swept as the comb of one period of the shadow's copies (profile.rs comb_solid): exact inside
    the workpiece, certified by the period's moment. fine-thread-with-sharp-crests: 4.0 s (old
    runner 5.6 s), 6.5e-9 against the closed form; the volume uses the boundary integrator (gprop
    took 18 s on the 21 turns of helicoids).
  - **Variable-lead screws (H, partly).** occt-motion `VariableScrew { axis, rise }`: turned `t`
    about the axis and risen by the polynomial `rise(t)` (steady when it is linear). The general
    route sweeps a ball at a growing lead (tube closed form, 1.3e-8). square-thread-at-a-growing-
    lead is not swept yet: the whole bar is refused (circles about the axis meet it twice, and the
    containment check catches the double count the volume integral cannot), and the bar trimmed to
    the cylinder of radius 6 has a face sliding within itself that winds round the cylinder, which
    the general route does not build yet (it builds only flat such faces).
  - **Tools built any way (a1's prism box).** A box from a sketch and an extrude (MakePrism) turned
    about an axis through its middle was refused: two bottom edges whose shadows coincide run
    opposite ways, and the layered route matched them at proportional parameters as if they ran
    the same way. Aliases are now stored running alongside the arc they stand for, and an alias
    stopping at the arc's end (speed zero there) gets its end tangent from the chord, not from a
    three-point derivative of noise. tests/tool_construction.rs sweeps one box built four ways
    (MakeBox, prism up, prism down from a reversed sketch, six faces sewn with scrambled wires)
    under a slide, a slide along its faces, a turn, a screw and a path, all equal (2e-10 against
    the turn's closed form).
  - **Paths joined without Booleans.** Pieces whose envelopes run on through a joint (a round mill
    along a tangent line-arc-line) are sewn: caps at the joints dropped, planar regions in the tool's
    flat planes rebuilt from the free edges. Steady pieces' volumes (and the union's) use the boundary
    integrator, one frame per piece. bull-nose-along-line-arc-line as one PathMotion through
    `sweep_cut_general`: 0.44 s, 7.8e-12 against the closed form (the old runner 0.62 s; three
    `sweep_cut`s in sequence 3.8 s, nearly all in the Booleans against the previous cut's slot,
    whose faces touch the next sweep along the joint; the fused pieces 5 s).
  - **Planar-polyline ball-end mill sweeps (`ball_path.rs`).** `sweep_cut_general` recognizes an
    upright ball-end mill (hemisphere + coaxial shank cylinder + flat top, verified against its
    analytic volume) carried along any `RigidMotion` whose `breaks` and `steady_on` split it into
    consecutive pure slides in one vertical plane advancing monotonically along a horizontal
    direction, with non-crossing concave miters and a flat top clearing the workpiece inside the
    shank. It builds the exact elementary B-rep in closed form (lower half-cylinders trimmed by
    great half-circles or angle-bisector half-ellipses with clamped cubic pcurves, spherical lunes
    at ends and convex corners, start/end shank half-cylinders, planar side walls, flat stadium top
    cap), certifies its volume against the closed form to 1e-6, and passes `tolerance::honest` and
    `valid::check`. `cnc/ball-end-surface-raster` (41 three-axis raster passes): 13.0 s wall (17.6 s
    CPU on 2 threads), valid single solid, volume and area within 5e-10 of expected. tests:
    `occt-solidsweep/tests/ball_path.rs`.

## Open follow-ups across crates

- bopds/bop (General Fuse with many overlapping tools), open, write_exact dumps that read back bit for bit in
  `/data/occt-bench/a3-scratch/open/` (NOTES.txt there gives each one's replay and numbers). Expected: one valid solid.
  - `cnc/ball-end-surface-raster` chunk 5 (block plus 48 sweep pieces): valid but 10 solids. It is the first wrong
    chunk; chunks 6, 7 and 11 build on its output (22 solids at a negative volume, 117 solids invalid, then the
    occt-math panic below).
  - `cnc/five-axis-dome` chunk 0 is valid, but leaves vertices at 1e-3 to 6.6e-3. Three sources: PerformEF grows a
    pave vertex towards the touch point of a circle grazing a curved face (OCCT's on-pave rule; along a tangential
    contact that point is determined only to about the square root of the tolerance, 1e-5 to 7.5e-4 from a vertex
    already on the face); MakeBlocks `make_edge`; and `attach_existing_pcurve` (9.1e-4). Chunk 1 then fails:
    24 solids, invalid, a vertex at 12.1. Its single-tool minimum (block plus tool 2) is invalid in OCCT 8.0.2 too.
  - Both cases are also too slow for the 60 s limit with the current runner, even before these failures
    (67 and about 50 chunks of 2–20 s each).
- occt-math: `NewtonMinimum` met a NaN Hessian in raster chunk 11 and panicked indexing the eigenvalues. It now
  returns `FunctionError` (`tests/newton_non_finite.rs`). Which caller produced the NaN is not traced yet.
- occt-solidsweep, a groove that crosses itself and folds (`swept/bull-nose-along-a-looping-spline`, a convex
  bull-nose translated along a looping Bezier): plan, not started. (1) Passing a point twice: `sweep(K, ∪ Iᵢ) =
  ∪ sweep(K, Iᵢ)` exactly, so cut the motion into intervals none of which passes a point twice (cut between the two
  times of each self-crossing of the groove), sweep and certify each by its own flux, unite them through BOP, and
  certify the union too (`vol(A) + vol(B) = vol(A ∪ B) + vol(A ∩ B)` and an independent total), since BOP can lose
  volume at tangent joints. (2) The fold: where the curve's radius ρ(t) is below the tool's radius r(z) at some
  height (1.79 against 2 here), the inner contact's sheet reverses between the two cusp times of the inner offset
  (a swallowtail). Per height slice, for a disc of radius r on an arc of radius ρ < r, every point of the reversed
  inner offset lies inside the disc at either end of the stretch (`|q(t) − p(a)|² = ρ² + (r−ρ)² + 2ρ(r−ρ)cos Δ ≤
  r²`), so over such a stretch the sweep is the outer sheet closed by the tool's two end places, the end places
  trimmed against each other; the stretch of heights that fold changes with t, which is what makes this a
  construction of its own. Until then it is refused (the sheet's normal turns over).
- Performance, all crates: small occt-gp accessors are not inlined across crates without LTO. Benchmark with `cargo run --release --config profile.release.lto="fat" --example bench`, and consider `#[inline]` on gp accessors (side card S1).
- occt-gp: add unchecked Circ/Elips/Hypr/Parab constructors and an unchecked `Vec2d::angle` (occt-intana needs OCCT's accept-anything behaviour there); `elslib::*_d2/_d3` lack `#[inline]` (occt-geom elementary-surface D2 is 0.74–0.92x without LTO);
  Trsf multiply tuning; NaN-vs-Err cases not in goldens (`Pln(A,B,C,D)` with A=B=C=0, three 2D degenerate inputs);
  goldens use one seed each.
- occt-bspl: not ported: PLib Jacobi/Hermite, EvalLagrange, EvalCubicHermite, EvalLength, U/VTrimming; BSplCLib
  MovePoint(AndTangent), FunctionMultiply, FunctionReparameterise, MergeBSplineKnots, TangExtendToConstraint,
  Intervals; BSplSLib Interpolate, Iso, Reverse, PolesCoefficients, CoefsD0..D2, MovePoint, FunctionMultiply. Bezier
  curve D1/D2 is 0.76x OCCT. 5 of 8 surface benches 3–11% slower.
- occt-math: not ported: PSO, GlobOptMin, BullardGenerator, FunctionAllRoots, FunctionSample, Uzawa. Gauss 3×3 1.33x
  slower (value-type copies), SVD 1.21x slower (bounds checks).
- occt-geom: OCCT 8 EvalRepresentation hooks, MovePoint, Geom_OsculatingSurface branch and AdvApprox iso-curves for
  offset surfaces (return NotImplemented); offset B-spline surface D2 allocates per call (0.85x).
- occt-topo: polygons/triangulations, BRepTools::Write, BRepLib. Deep exploration and
  building are slower than OCCT (atomics + an allocation per child list). The TopTools maps now remove a key in time
  of its probe run (they rebuilt the table on every removal: BRep_Tool::IsClosed on a shell was quadratic).

- occt-gprop: private stand-ins for GeomAdaptor_Surface, Geom2dAdaptor_Curve, Adaptor3d_CurveOnSurface subset, Bnd_Box2d/BndLib_Add2dCurve, BRepTools::UVBounds: replace with the occt-geom/occt-bnd versions when committed (its doc also lists math_FunctionRoots as missing: wrong, occt-math has it). 3 shapes still skipped by a hard-coded check although CurveOnPlane now exists: remove the skip. VolumePropertiesGK OnlyClosed needs BRepCheck. Fixed volume path 1.10x slower.

- occt-extrema: not ported: Extrema_GenExtPS, ExtPExtS, ExtPRevS (point projection on B-spline/swept/offset surfaces returns NotImplemented), ProjLib approximation branches (ComputeApprox, PerformApprox; 863 golden cases skipped), GCPnts_TangentialDeflection (233 skipped), curve-curve/curve-surface/surface-surface extrema.

- occt-bnd: not ported: BoxOptimal for free-form (needs math PSO), Bezier/BSpline/swept/offset surface boxes (BRepBndLib fails on such faces), Bnd_OBB, AddOptimal/AddOBB, triangulation paths, Bnd_BoundSortBox. occt-gprop can drop its private bnd2d.rs for occt_bnd::brep_bnd_lib::uv_bounds.
- occt-convert: not ported: ConcatG1/C1, C0→C1 (need BSplCLib additions + GeomLProp continuity), approximation classes, SurfToAnaSurf, CurveToAnaCurve. Slow paths are occt-bspl interpolate/trimming_poles and Pnt::transform. Commit 44f9991 lacks its Co-Authored-By line (local history, left as is).
- Shared adaptors: occt-gprop and occt-bnd each carry a private Adaptor3d_CurveOnSurface; a shared one (occt-geom) plus BRepAdaptor_Curve/Surface (occt-topo or a new crate) would remove both.

- occt-prim: BRepPrimAPI_MakeRevol / BRepSweep_Revol / BRepSweep_Rotation are now a line-by-line port checked against OCCT (goldens/prim_revol.json, 33 cases, all shapediff-Identical; the earlier revol.rs was an unchecked reimplementation that built other frames and pcurves). Not ported: MakeHalfSpace, BuildCurves3d except degenerated edges. Private helpers to move: BRepTools::Update/IsReallyClosed, BRepLib::SameRange (to occt-topo or occt-brepbuilder), GeomAdaptor_SurfaceOfLinearExtrusion (to occt-geom; SurfaceOfRevolution also needed).
- occt-topo: `curve_on_surface_index` now returns `None` past the last pcurve, as documented (fixed by the coordinator 2026-12-19).

- occt-int2d: not ported: the Geom2dAPI_InterCurveCurve(C1, Tol) wrapper (its engine, GInter::perform_self, is ported). Private helpers to move: math_FunctionSample/FunctionAllRoots (to occt-math), 2D point/curve extrema GCurveLocator/GenLocateExtPC/GFuncExtPC and ExtElC2d(Lin2d, Elips2d) (to occt-extrema); polygon interference could become a shared Intf crate.

- occt-shapediff: brep_write belongs in occt-topo beside the reader; occt-prim writes +0 where OCCT writes -0 in 40 shapes (cosmetic); bounding boxes only for elementary geometry; matching is greedy; Hausdorff is sampled.

- occt-classify: not ported: IntCurveSurface polyhedral path (3D classification fails on solids with B-spline/extrusion/revolution faces; 11 of 78 golden solids partly skipped), UseBToler path, non-line curves, free-form edge/line extrema, ExtPExtS/ExtPRevS, FClass2d thin-wire refinement, BRepClass3d::OuterShell. Private helpers to move: 2D/line extrema, UBTree/mt19937, LProp, TopTrans, IntCurveSurface, BRepAdaptor_Surface stand-in.

- occt-brepbuilder: not ported (wave 5 agent occt-brepbuilder2 takes them): SameParameter, SameRange, BuildCurve(s)3d, MakeShell, MakeFace(wire)/FindSurface, EncodeRegularity, OrientClosedSolid, MakeEdge2d, MakeWire::Add(list), BRepTools_Modifier-based Transform/GTransform/Copy, Sewing; GCPnts_TangentialDeflection (blocks 1,120 ops). occt-bnd AddUVBounds(F,E) should be public; BRepTools helpers → occt-topo.

- occt-approx: not ported (taken by occt-approx2): ResolConstraint (needs math_Uzawa), AppDef_Variational, weighted smoothing forms, AdvApprox, Approx_SameParameter, Approx_CurveOnSurface, GeomLib. Speed 1.3–1.9x slower (row-slice API in occt-math Matrix/Vector likely fix). PLib::EvalLagrange lives in occt-approx/src/plib_ext.rs (belongs in occt-bspl). goldens/approx_lsq.json is 16.3 MB.

- occt-check: not ported: BRepAlgoAPI_Check (needs booleans), ValidateEdge exact method (needs GeomLib_CheckCurveOnSurface), parallel mode. 13 statuses unreached by goldens. Private helpers to move: LocateExtPC (occt-extrema), ValidateEdge/PrecCurve (BRepLib), checked CurveOnSurface (occt-topo's swallows CurveOnPlane errors), dir_nc (occt-gp).

- occt-extrema: ExtPC runs SearchOfTolerance once per free-form curve, OCCT before every projection (11 D1 evaluations each, results unchanged).
- occt-extrema2 private copies to move: math_GlobOptMin (occt-math), dir_nc (occt-gp), CurveTool accessors (occt-extrema), GCPnts Length (merge with occt-brepbuilder2's).

- occt-approx2: not ported: Approx_CurvlinFunc/CurvilinearParameter (GCPnts lives in occt-brepbuilder2, which depends on this crate: move GCPnts lower first), AppDef_Variational + smoothing forms, rest of GeomLib (Check*, CheckCurveOnSurface, Extend*, IsClosed, NormEstim, Inertia, IsPlanarSurface, Tool, Interpolate, ...), Geom(2d)Convert_ApproxCurve (layering: AdvApprox sits above occt-convert). ResolConstraint is ready to wire into occt-approx's interior constraints. 133 GeomLib SameRange records on offset 2D curves skipped.
- occt-brepbuilder2 private copies: Extrema_ExtPC with the GCPnts branch, math_PSO, 2D GeomLib::GTransform. GCPnts UniformAbscissa on curves-on-surface not covered (OCCT takes hours per op).
- occt-extrema2: skipped records: 9 cc2d (GCPnts_TangentialDeflection in the 2D curve tool), 425 cs (surface boxes for revolution/offset/partial Bezier/out-of-range B-spline). Private copies: extrema2d/ext_pc2d (from occt-classify → occt-extrema), pso (→ occt-math), surface_box (→ occt-bnd). OCCT computes `math_Vector / x` as `* (1./x)`: occt-brepbuilder2's gcpnts/pso.rs divides and may be 1 ulp off on untested paths.
- occt-brepbuilder2 gaps: SameParameter C0 branch (needs C0BSplineToC1 + CurvilinearParameter), NurbsConvert/GTransform on faces (needs ProjLib_ComputeApprox, GeomLib_CheckCurveOnSurface) — both taken by occt-projapprox; OrientClosedSolid on free-form faces (classifier polyhedron path); ReShape history.
- occt-intss: 36 end-to-end cases not run: old polyhedron PrmPrm overloads (IntPatch_PrmPrmIntersection's self-intersection path, about 3,600 OCCT lines, 21), offset surfaces in IntPolyh grid (14), ProjLib_ProjectOnPlane PerformApprox (3, occt-projapprox). The 2 extrusion self-intersection cases now run (the domain-less GInter(C, TolConf, Tol) is ported in occt-int2d). Private copies: FunctionAllRoots + Brent (occt-math), 2D point/curve extrema + GenLocateExtPS (extrema crates), GeomGridEval, TopTrans (occt-classify), polygon interference (occt-int2d). `make goldens` writes only the default part of multi-part oracles (see docs/intss/*.md).
- occt-shapeanalysis: `FreeBounds::from_shape_toler` non-shared constructor → `NotImplemented` (needs `occt-sewing`); `IsOuterBound` multi-wire faces → `NotImplemented` (needs `occt-classify`); conic `transform_pcurve` approx branch uses `QuasiAngular` instead of `Geom2dConvert_ApproxCurve` (`occt-projapprox`); `check_self_intersecting_edge` calls `GInter::perform_domains` pending single-curve self-intersection in `occt-int2d`. Follow-ups: implement `GcCurve` for `BRepAdaptorCurve` in `occt-brepbuilder2`; move `validate_edge_approx` to `occt-brepbuilder`; consider `is_periodic_3d`/`2d` helpers in `occt-geom`.
- occt-inttools: private helpers to upstream (`gce_make_circ_3p`, `find_valid_range`, `BndLib_Add3dCurve::Add` over `CurveAdaptor`, `project_line_on_plane`, `polygon_properties`); `IsCurveValid` needs single-curve 2D self-intersection (`occt-int2d`); `Bnd_OBB` and `Geom2dHatch_Hatcher` caches; parallel `FaceFace::Perform`.
- occt-geomfill: deferred `Pipe`, `SectionPlacement`, `LocationGuide`, `FunctionGuide`, `ConstrainedFilling`, `Gordon`, `NetworkSurface`, `CircularBlendFunc`, `CoonsAlgPatch`, `TgtOnCoons`, `Boundary*`; `Law_BSpline::MovePointAndTangent` and `AppSurf::PerformSmoothing` return `NotImplemented`; `Sweep::BuildAll` `myForceApproxC1` post-pass pending `GeomConvert_ApproxSurface`. Private helpers to upstream: `eval_lagrange` (`occt-bspl`), `GeomConvert_ApproxCurve` (`occt-projapprox`/`occt-convert`), `cslib.rs` (deduplicate with `occt-geom`), `inertia.rs` (`occt-approx2`), `Approx_SweepApproximation` (`occt-approx2`).
- occt-shapefix: private helpers `src/project_curve.rs` (`ShapeConstruct_ProjectCurveOnSurface` subset) and `WireVertexAnalyzer` (`ShapeAnalysis_WireVertex`); partial/stubbed methods include `Wireframe::merge_small_edges` (`mode_drop = false`, no `ShapeConstruct::JoinCurves`), `Wire::{fix_self_intersecting_edge, fix_notched_edges, fix_tails, fix_gap2d}`, `Face::{fix_missing_seam, fix_loop_wire, fix_wires_two_coinc_edges, fix_periodic_degenerated, fix_split_face}`, `FixSmallFace::{split_one_face, fix_pin_face, fix_face, fix_shape}`, and multi-patch `ComposeShell::perform`.
- occt-mesh: `Delaun::mesh_left_polygon_of` takes minutes on a face of cnc/pocket-with-an-island (STL path only: add_link and its hashing, 90% of the time; the STEP path the benchmark times does not mesh). Output stored in `MeshResult` without modifying `occt-topo`; not ported: Delabella secondary triangulator, `DiscretFactory`/`DiscretRoot`, `BRepMesh_Triangulator`. Follow-ups: attach triangulations/polygons in `occt-topo` for incremental reuse; extend `occt-bnd` `BRepBndLib::Add` for `Bezier`/`BSpline`; deduplicate private `src/cslib.rs`; add non-canonized revolution/extrusion/spindle-torus golden cases; LTO & `Delaun` container tuning.
- occt-bopds: deferred PaveFiller edge-case branches (full `PostTreatFF`, `ProcessExistingPaveBlocks`, `UpdateExistingPaveBlocks`, `CorrectToleranceOfSE`, `PutSEInOtherFaces`, seam-edge face-shifting in `_6.cxx`, `fill_pi_steps` stub, `Bnd_OBB` filtering, `Geom2dAPI_ProjectPointOnCurve` fallback in `fill_paves_de`, `trsf_to_point` for curved far-from-origin shapes); `BRepLib::FindValidRange` is private in `occt-inttools`; `src/shape_ext.rs` (`ShapeExt` trait) could move to `occt-topo`.
- occt-brepfill: deferred BOP-dependent / secondary classes (`AdvancedEvolved`, `Draft`, `TrimShellCorner`, `Filling`, `Evolved`, `OffsetWire`) return `Err(Error::NotImplemented)`; sharp-corner `Right`/`Round` transitions with `nb_trous > 0` wait on `TrimShellCorner`/BOP; `ACRLaw` / `set_auxiliary_spine` wait on `GeomFill_LocationGuide`; `EdgeOnSurfLaw` / `set_spine_support` wait on `TrihedronLaw` impl for `Darboux`; `orient_closed_solid_shell` falls back to exact signed volume when `occt-classify` returns `NotImplemented` on BSpline faces; private helpers to upstream (`remove_locations_compound`, `GcBRepCurve`, `GeomConvertApproxCurve`, `brep_lprop_continuity`, `check_planar_surface`).
- occt-bop: upstream `occt-bopds` `ShapeSet` hashes *with* orientation (`hash_same_oriented` vs `hash_same`, worked around via `LocalShapeSet`), `process_de` leaves `has_reference() == true` with empty `pave_blocks`, and `1e-7` vertex/edge tolerance diffs on curved Booleans (all `0.000e0` Hausdorff); `ShapeUpgrade_UnifySameDomain` not yet ported (`CellsBuilder` edge/face IB removal); `BuilderSolid` and `FillImagesSolids` are sequential; `PaveFiller::report()` visibility; 7 `occt-check` curved-pcurve checks skipped pending `Geom2dInt_GInter` free-form self-intersection.
- occt-blend: `ChFiDSFilSpine::compute_law` uses piecewise `LawConstant`/`LawS` (full `mklaw` Hermite slopes deferred); `ChFiKPartDS` stand-in until `TopOpeBRepDS` is ported; `chfikpart::compute` defaults face orientations to `Forward`; add tilted-axis `ChAsymPlnCyl` golden for `gp_XYZ::Multiplied` quirk; private helpers to upstream (`cslib.rs`, `geom_fill_circle.rs`, `BRepCurveRef`, `make_circ_3p`).
- occt-feat: PerformFromEnd, the gluing GlobalPerform (unreachable in 8.0.2), LocOpe_Revol's angledec and the other features (MakeDPrism, LinearForm, RevolutionForm, RibSlot, Gluer, SplitShape) not ported. MakeDPrism needs LocOpe_DPrism, which builds its draft with BRepFill_Evolved / OffsetWire (MAT, bisectors: not ported); LinearForm and RevolutionForm are BRepFeat_RibSlot (about 2,700 lines) plus LocOpe_Gluer, BRepAlgoAPI_Section and BRepExtrema_ExtCF; the 2e-7 vs 1e-7 Boolean tolerance follow-up shows in 20 of the 30 prism shapes and most revol shapes. MakePipe's up-to forms fail as in OCCT (GeomConvert refuses an unbounded line; PipeLine along an arc is null in OCCT and in the port).
- occt-offset: ~~upstream panic caught in `occt-classify` (`brep_class3d.rs:1449-1450`)~~ (**fixed in `0d41be6`**; follow-up: add `SolidClassifier::load` and call it in `occt-bop/src/bopalgo/builder_solid.rs:343`); `DraftAngle`/`MakeDraft`/`MiddlePath`/`MakePipe` deferred; `MakeWireOffset` covers closed planar Line/Circle contours (spline/open awaits `BRepFill_OffsetWire`); `box_10x20x30 +2.0 arc` matches `26/48/24` and `1.28e-14` Hausdorff but `occt-check` flags `valid = false` on trimmed pole wire; 2 minor error quirks (`cyl -12`, `box_top_open -6`). The shape recognizers of `curved_offsets.rs` (spheroids, slant-cut cylinders, ...) are shortcuts, not OCCT ports; the spheroid one now reads the ellipse through the Geom_TrimmedCurve a faithful BRepSweep_Rotation puts under the surface of revolution (it declined every revolved spheroid after the MakeRevol port).
- occt-hlr: `HLRTopoBRep`, exact curved-surface hiding / `HLRBRep_CInter` / `InterCSurf`, iso-line generation, `MoveOrInsertPoint` surface re-projection on coarse meshes, dual-polygon seam export in `oracle/hlr_poly.cpp`, and `prism oblique` exact hiding deferred; 13/35 poly bucket counts exact (box 5/5, prism 5/5).
- occt-shapeupgrade: Bezier conversion classes, `FixSmallCurves`/`FixSmallBezierCurves`, `RemoveLocations`, `ShellSewing` deferred; `UnifySameDomain` `f_mod` counts slightly below OCCT in `safe_input_mode`; a full ring of a cone, torus or sphere in pieces stays in pieces (its new seam is not made); `divide_angle` keeps original cap circle edges on cyl/cone (exact F and area); `tilted_plate` and `offset_step` goldens ready to add to tests.
- occt-fillet: the general builder still integrates the whole solid after each step (half of integration/nist-ctc-02 before 5f6c9b2, a third after). Keeping each face's volume term across steps would cut that, but a term depends on the reference point (the solid's rough barycentre), and terms about one fixed point differ from it by up to 1e-7 relative: exact reuse needs Gauss to return each face's vector area as well, so the terms can be moved to the new point. `MakeFillet2d` and general freeform multi-stripe `TopOpeBRepDS` reconstruction deferred; extend `solid_builder.rs` to non-axis-aligned prisms, multi-edge var-radius chains, arbitrary `Law_Function`, and asymmetric 3-edge box chamfers; replace sampled sphere-arc cubic Hermite pcurves with exact analytic projection; extend `occt-blend::chfikpart::fcts::proj_pc` to `Circle`/`Ellipse`.
- occt-envelope, a face gear the worm only just begins to undercut: the public spiroid with its taper between 2.7°
  and 3.9° is refused (2.6° and 4° build). The undercut starts at the blank's inner rim there, and the flank's cusp
  leaves a sliver 8e-5 wide (at 3°) which the side steps of `trim.rs` pass over, so the points along one trimming
  curve classify differently ("a piece of a trimming curve on patch 4 classifies differently along its length").
  Reproduce with `cargo run --release -p occt-envelope --example hob_taper -- spiroid taper=3`
  (`crates/occt-envelope/examples/hob_taper.rs`). A likely cure, not tried: bound a side step by the distance in the patch's own
  parameters to the nearest other trimming curve.
- occt-envelope, swept threads refused because a crossing's end is not certain: `cargo run --release -p occt-envelope
  --example thread_sweep -- x1=45`, or `t1=1.3`, or `t0=0.2 t1=1.2` (an end on a glue, 2e-4 to 2e-5 of the size),
  `x1=38` (two sheets at sin 2.8e-4), `taper=-3 pitch=10` (an end at a corner of both patches).
- LAYERING CLEANUP (one dedicated agent, when no one depends on the crates in flight): move GCPnts, AdvApprox/PLib Jacobi, LocateExtPC, GlobOptMin and the other private copies listed above to their proper lower crates.

## OCCT 8.0.2 bugs found so far (reproduced on purpose, documented per crate)

- classify: BRepClass_FClassifier::Position() read uninitialised when no edge is found.
- inttools: `IntTools_EdgeFace::Perform()` on a default-constructed (unset edge) instance segfaults (`SEGV` on `0x48`) inside `BRep_TEdge::Degenerated()` via `IntTools_EdgeFace::CheckData()`.
- shapefix: `ShapeFix_ComposeShell::Perform()` segfaults (null `Context()` deref in `LoadWires`) unless `SetContext` is called first (Rust auto-initializes a default `ShapeBuildReShape` context).
- topo/brepbuilder: BRepLib::UpdateTolerances is nondeterministic run to run when a vertex is shared under two locations (hash map keyed on memory addresses; 15 of 300 shapes); MakeSolid(CompSolid) likewise. Not reproducible by any port; tests accept vertex-tolerance-only differences there.
- approx: 7 undefined-behaviour patterns (math_Householder OOB read with more poles than points, uninitialised multiplicities in BSplineCompute with knots + cutting, heap overflow in Geom2dAPI YValues, BFGS from uninitialised values, LeastSquare reading unwritten entries with CurvaturePoint ends, band-matrix overflow in Interpolate, uninitialised `tolreached` in ComputeLine).
- check: segfault on an edge without a 3D curve on a plane (null down_cast in BRepCheck_Edge::InContext); BRepCheck_Shell::Closed can never report RedundantFace (`if (!mapS.Add(aF))` never true).
- extrema2: Extrema_ECC on an untrimmed hyperbola loops forever (NaN distance); math_GlobOptMin::ComputeInitSol reads an uninitialised value when the box centre is outside the curve ranges (run-to-run evaluation counts); Extrema_ExtCC::Points on a parallel result reads past its list.
- approx2: math_Uzawa sizes Errinit by columns but fills it by rows: heap overflow whenever there are more constraint rows than unknowns (OCCT crashed/aborted in 47 cases); after a math_Crout failure OCCT reads an undefined inverse.
- math: `Vector::Invert` midpoint with lower bound ≠ 1; `SetDiag`/`Transpose` wrap with LowerRow ≠ LowerCol;
  `Householder(A, matrix B)` out-of-range read; Crout's inverse upper triangle uninitialised; two declared but
  undefined methods.
- bspl: 6 out-of-bounds read/write cases (ASan) and an uninitialised-stack extrapolation branch.
- extrema: ProjLib_ComputeApprox segfaults on some curves not lying on the surface; ExtPC segfaults when a range's start is past its end.
- geom: release-build crashes in BSpline Segment with a wide tolerance, IncreaseDegree on unclamped curves, Geom2d
  SetNotPeriodic (full list in occt-geom.md).

## Holes narrower than the tolerance

One rule, for every builder that grows or shrinks a solid around a hole or a round (occt-offset,
`make_offset.rs`: `hole_after_growth`, `round_after`, `closing_change`):

- **The modelling tolerance** here is `max(tol, 1e-6)`: the sewing tolerance these builders use,
  and the least uncertainty a STEP file of the result declares (`step_write`: 1e-6, or the
  largest edge tolerance). A circle narrower than the file's uncertainty may be merged by any
  reader into a point, another circle or nothing, so such a hole or neck must not leave the kernel
  as an edge of its own.
- **A hole grown to within the tolerance of its axis is closed.** Grown by `g` a hole of radius `r`
  keeps a wall of radius `r - g`; where `r - g <= max(tol, 1e-6)` there is no wall, and each mouth
  is taken at radius `g`, so that the tube over the rim is a horn torus that comes onto the axis
  exactly (its pole a true singularity, not a circle of radius 1e-8 sewn shut). The solid gains
  `pi rho² L` of wall and `pi g rho (2g + rho - pi g/2)` (first order 1.35 g² rho) at each mouth,
  rho = r - g. Where that is more than **1e-7 of the volume** (taken as the solid before growing,
  which the result contains) the offset is **refused**, never returned. In brep-bench's ranges it
  is below 1e-8 (the 13 wrong instances below: within 7.1e-10 in volume, 8.5e-9 in area). A wall
  wider than the tolerance is kept exactly, and the sewing tolerance is held under a quarter of
  the narrowest wall kept.
- **A round left narrower than the tolerance is sharp** (`round_after`): a box shrunk to within
  1e-6 of its fillet radius, or a bored block's rounds shrunk likewise, has sharp edges with its
  faces exactly where they are. This moves the volume by (1 - pi/4) r² and the area by
  (2 - pi/2) r per length of edge.
- **Tori are written as tori** (`step_write::revolution_as_torus`): a circle turned about an axis in
  its plane is `TOROIDAL_SURFACE`, or `DEGENERATE_TOROIDAL_SURFACE` where the tube reaches the axis,
  with the part the face lies on (outer, or the inner lemon) and the face's sense taken against the
  torus's own normal (toward the tube's centre on the inner part). A tube within 1e-12 of its axis
  is written as a horn torus. Readers then know where the surface meets its axis; written as a
  general SURFACE_OF_REVOLUTION, the brep-bench reader took its pole at the far crossing of a
  spindle's profile and counted the inner lemon in the area (+3e-6 to +1.1e-4 at growth/radius
  1 + 1e-3 to 1 + 1e-2). Our reader takes the degenerate torus as Geom_ToroidalSurface, as OCCT does.
- The 13 wrong instances of brep-bench `offset/plate-drilled-off-center-grown` (10 of 80) and
  `offset/blind-bored-block-grown` (3 of 80) at the trunk, by reader:
  - growth/radius - 1 from -2e-8 to -4e-8 (wall 1.5e-8 to 3e-8, under the old 2e-6 cut, so no
    wall, the band ending at a circle that sewing at 1e-6 shrank to a point off its axis): OCCT
    7.9.3 read volume and area right; the harness's reader integrated to that point as a pole
    and missed 2.5e-3 of volume (plate 7/3, 42/7, 99/1, 99/7, blind 1/13).
  - -4e-8 to -7e-8 (wall 1.2e-7 to 2.1e-7, kept as a band edge only): OCCT read the volume right
    but left 2 free edges (BRepCheck: self-intersecting wire); the harness said the faces do not
    close (plate 1/15, 13/5, 13/13, 13/15, 42/11).
  - +8.3e-4, +5.1e-3, +7.8e-3 (spindle tori, not below any tolerance): every solid and both
    readers' volumes right; the harness's area +3e-6 to +1.1e-4 from the far pole (plate 1/7,
    blind 1/3, 99/12). A different cause, fixed by writing the degenerate torus.
  After: all 160 instances pass; growth/radius - 1 = +-10^k, k from -12 to -1, centred and off
  the centre, plates and bores (168 files), all within 7.3e-9 of the closed forms by both the
  harness's reader and OCCT 7.9.3, closed and valid in OCCT; before, 24 of 168 were wrong.
  `occt-io/tests/offset_hair_holes_step.rs` (through STEP and back, the file's circles against
  its uncertainty, and brep-bench's reader with `BREP_BENCH_MASS` set),
  `occt-io/tests/revolved_circles_as_tori.rs`.
- The same band elsewhere, run through the harness at +-10^k: shell/tray-with-a-rounded-floor
  (thickness to its round), offset/rounded-block-shrunk (shrink to the round),
  offset/blind-bored-block-shrunk (shrink to the fillet: a 1.5e-7 round left open by the
  trunk, now sharp; depth to the shrink), offset/drilled-plate-with-posts-grown (growth to the
  radius), the bore's level and cusp boundaries, shell/sphere-open-at-a-cut (its sealed neck and
  equator), thicken/spherical-cap-outward (hemisphere), shell/prolate-spheroid-past-its-tip,
  edit/bearing-bore-moved-through-rim: all pass.
- The eighth-of-a-ball corners of the grown drilled plate, bored block and countersunk plate
  keep their degenerated pole edge; dropping it left each such face's wire open in UV, and
  every one of those solids failed BRepCheck in memory (they read back valid).

## Triangles that close

The triangles of a closed solid must close: each side used once each way (`occt-io/tests/stl_closes.rs`). Graded by
its triangles instead of its STEP file, 76 of brep-bench's 705 cases failed; four faults and what replaced them:

- **An edge used at two places** (the rims of a prism, the ends of a slide) had the interior points of both at the
  first: `edge_discret::to_curve_adaptor` handed `GCPnts` the bare curve without the edge's location. A porting
  mistake.
- **A placed face was placed twice** by `MeshResult::triangulation_for_face` and by `HLRBRep_PolyAlgo`, the nodes
  being placed already. The nodes now stay as they were made, and `MeshResult::occurrence_of` says which triangles an
  occurrence of a face has and what moves them there. The polyhedral hidden-line algorithm also tells edges apart by
  their location now, as OCCT's `IsSame` map does. A porting mistake.
- **A face is meshed at each of its places in one shell** (`model_builder::face_homes`), where OCCT meshes a TShape
  once: its rims there are other edges, cut by other neighbours. A shell used again (parts of an assembly) is still
  meshed once. A departure from OCCT.
- **Triangles with their corners on one line** (at the apex of a cone, two nodes of a ruling with the pole) were
  dropped from the STL by an absolute area of 5e-13, which opens the mesh, and loses every triangle of a part a few
  microns across. `tidy::merge_flat_triangles` gives the middle corner to the neighbour across the long side, and
  the writer drops only a triangle two of whose corners are written as one point. A departure: OCCT keeps the flat
  triangles, without a normal.
- **Two faces joining the same two points of their shared rim** (tangent sheets, as in Viviani's cut) put four
  triangles on one segment, and so does one face folded at its pole, or a chord along an edge that is one segment:
  `tidy::part_shared_chords` cuts all but one of them. Two edges between the same two points that are one segment each
  would be the same segment: `model_healer::part_doubled_edges` cuts all but one. Departures.
- **A face that does not end on its rim** (an ear left out beside an arc, a face narrower than its parameter tolerance
  or whose rim crosses itself as chords; OCCT 7.9.3 leaves the same holes, and marks the last kind failed):
  `rim_cover::cover_rim` compares each face's triangles with its rim, segment by segment, and fills what is missing;
  where next to nothing usable was made it triangulates the face from the rim alone (ears, holes bridged) and refines
  that to the surface. A face that already ends on its rim keeps its triangles as they are. A departure.
- **`ShapeFixWire::fix_shifted` was a shortened version** that wrote the range of a reversed edge back to front and
  lost one pcurve of a seam. It is now the whole of OCCT's, and the grown Reuleaux and Meissner bodies use it: each of
  their torus patches had one pcurve a period away from the rest of its wire.

Still open, 6 of the 76 (`int-scratch/meshbad.sh` in the benchmark notes): scale/micron-cylinders-crossed (its integrated volume, not its triangles), singular/block-partitioned-by-saddle-and-plane
(a partition: more than two faces on an edge), tangent/thin-lens (half a micron thick, against the smallest deflection
of 2e-7), and three that take over a minute at the deflection that would do: tangent/pole-cap-a-ten-thousandth-high (the
sphere's grid has as many columns beside the pole as on the equator, as in OCCT), sweep/helical-pipe-forty-turns
(1.25 million triangles: the search for the circles round a new point grows with their number) and
scale/plate-drilled-with-ten-thousand-holes (the exact area integral, not the mesh).

## Parts that stand somewhere else

A shape is moved by a `Location` on it; its geometry stays where it was made, and every reader has to apply the
placement. `occt-shadow/tests/moved_shapes.rs` runs each operation on a part at rest and on the same part turned and
shifted and holds the two results to be one. Of 58 operations 13 differed (a moved part refused, or a wrong result),
of the round-edge blends added later another one; none differ now. Two kinds of fault, all porting mistakes:

- **Geometry read without its placement.** `brep::tool::curve(e)` and `tool::surface(f)` return the geometry *and* a
  location (`BRep_Tool::Curve(E, L, f, l)`); `curve_transformed` and `surface_transformed` are OCCT's other form, with
  the location applied. Callers that dropped the location now use the second: occt-brepfill (location and section
  laws, placement of sections, sweep, corners, compatible wires, pipe), occt-inttools, occt-offset (engine, faces to
  draft, analysis, 2D offsets), occt-shapefix, occt-shapeanalysis, occt-shapeupgrade and the cone seam of occt-mesh.
  `BOPTools`' test for one curve under two edges takes the placements into account too.
- **Tables keyed by the body alone.** The top of an extrusion is its bottom moved: one body, two faces, two edges.
  A table keyed by the body's address takes one for the other; OCCT's `IsSame` maps do not. Now keyed by body and
  placement: the fillets' and chamfers' history (`Generated(top edge)` gave the bottom edge's face), lofts, pipes and
  sweeps, and the polyhedral hidden-line algorithm (it dropped the top face of an extrusion).

And three things found with them:

- **A smooth loft's edges kept the tolerance they were made with.** OCCT ends `BRepOffsetAPI_ThruSections` with
  `BRepLib::SameParameter` and `UpdateTolerances`; the port ran the first on copies it then dropped. It now works on
  the loft itself, and an error there is an error of the loft.
- **The ball at a corner of a rounded offset lacked its degenerated edge at the pole** in two of the builders, on
  purpose: the wire did not close in the parameter plane, and nine of brep-bench's offsets failed BRepCheck in memory
  (they read back valid).
- **`UnifySameDomain` lost or moved material**, see below.

New: `occt_brepbuilder2::modifier::Unplaced`, a copy of a shape with every placement worked into its geometry, with
the way from the old shapes to the new. All curves and point records are kept; a mirrored or scaled placement is
refused. The fillet and chamfer builders work on such a copy when their input is placed.

## Deliberate departures from OCCT 8.0.2 (results differ from OCCT on purpose)

- inttools (`BeanFaceIntersector`, the crossings of an edge and a B-spline face): the boxes of the pieces of the face
  hold their pieces. OCCT takes the points of a grid and lets every box out by one estimate for the whole face, made from
  how far the face reaches beyond its points along x, y and z, and by nothing from 30 points a side. For a face that lies
  askew that is too small: a piece the edge goes through is dropped, and a Boolean loses a corner of the body with no
  error. For small pieces it is far too large, and the search drags along thousands of them. Here a box is let out by the
  bound the poles give for the second derivatives (`int_cs::PatchBulge`), times the square of the grid's step within the
  piece; for rational and periodic faces by twice the bend measured on the grid, scaled the same way.
  Measured on 4,500 steep edges through random faces turned at random, a third each with few knots, with weights and with
  many knots: no crossing lost, in 16 s; before, 17 lost, in 101 s (`occt-inttools/tests/askew_spline_faces.rs`, which
  takes fewer with weights).
  Left, as in OCCT: from a piece of the edge that goes through a piece of the face twice, one crossing is found.
- bop (`bopalgo::grazing`): two flat-faced, straight-edged solids of which an edge of one runs by a face of the other
  under a tiny angle (sine below 2e-3, within 100 tolerances) are not given to the pave filler. At 1e-6 rad and a
  tolerance of 1e-7 the faces are within tolerance of each other for 0.2 mm beside the line they cross in; the pave
  filler's tests contradict each other there, a vertex grows by millimetres or a face is lost, and the volumes are
  wrong with no error (a 10 mm box and its copy turned by 1e-6 rad: up to the whole volume off; the section at 1e-7:
  0). Here the topology follows from signs alone, each worked out once: the side of a plane a vertex is on, the order
  of two crossings along the line two planes share, the way that line runs. Planes that are one within tolerance are
  told apart by moving the second solid's by an infinitesimal. Two crossings that come out the wrong way round by no
  more than rounding over the sine of the angle are put where the better known one is. Then points within tolerance
  are joined and strips too narrow for a face collapsed; faces that come to meet at an edge that way stay paired as
  they were. The outcome must have volumes that add up, be closed and pass `BRepCheck`, or the pave filler has it as
  before. Only for one argument, one tool, no fuzzy value and no gluing.
  Measured on blocks (plain, L-shaped, with a hole, with 3 to 8 sides) and copies turned by 1e-9 to 3e-3 rad, about
  axes askew and along the edges, against the closed form (`occt-bop/tests/grazing.rs`): 6 of 12,373 have a result off
  or a vertex wider than 1e-6; before, 3,129 of 4,582 at 5e-8 to 1e-4 rad.
  Left: a block with a hole, or a prism, hinged on one of its own edges at 1e-7 to 5e-7 rad. There rounding puts a
  crossing just outside the face it belongs to, and it goes to the pave filler.
- bopds (PaveFiller, `PutBoundPaveOnCurve`): the end of a section curve that runs out on the edge of a face gets its
  vertex. OCCT places the end in each face's parameter plane; where the faces are near tangent to each other the curve
  comes to the edge at a shallow angle, and its end lies on the edge to within the edge's tolerance and still beside
  it in the plane, so it is called outside. Without the vertex the curve has no block and all of it is dropped, with no
  error: a sheet swept by half a ring crossing the other half's end torus lost a section 4.7 long, whose end is 2.0e-7
  from an edge of tolerance 4.7e-7 (OCCT 8.0.2 loses it the same way; its face/face step finds the curve). Now such an
  end counts as on the face when the stretch of curve leading to it lies in both faces
  (`occt-solidsweep/tests/crossing_ends_on_a_rim.rs`).
- shapeupgrade (`UnifySameDomain`): what is merged must cover what was there. The merged edge is one curve through
  the whole chain, checked against every piece of it and against each face to within the edge's tolerance; every
  merged face must have the area of the faces it replaces and enclose nothing between itself and them
  (`union_edge::same_cover`, measured at 1e-8), and so must the shape as a whole. A merge that fails is taken back,
  with the vertices it removed, and the rest is merged again; at worst the shape comes back as it was. OCCT has
  no such check, and without it this port's faults passed unseen: a cone slid into itself and fused (339.47) came
  back as 264.54. Curves of the merged face are brought onto one turn of a periodic surface, holes included, on a surface of the face's own, and the wire
  fixer's `FixShifted` is off when the faces' edges are merged: it moves each wire into the surface's own range by
  itself, and so a hole away from the edge round it. A ring merged from pieces of a cone, a torus or a sphere all the
  way round would need a new seam; it stays in pieces (`occt-shapeupgrade/tests/union_edges.rs`).
- offset (`MakeOffsetShape`, `MakeThickSolid`): when the offset of a placed part is refused, it is tried once more in
  the part's own axes and the result moved back, with its history (`own_frame`). Some of the exact builders know
  only faces square to the axes; what is possible for a part at rest is now possible for it anywhere. OCCT has no
  such builders.
- intss (IntPatch_ImpImpIntersection, PutPointsOnLine): a root found on a restriction and kept as a new point
  is not put on a line that already holds a vertex of the same arc within the root's own tolerance (the one
  SearchOnBoundaries gives new points, min(1000 TolArc, 0.005)). Where an arc meets the other surface
  tangentially at its own vertex, the root finder places the root only to about the square root of the
  precision, well inside that tolerance of the vertex but farther than the vertex's own; OCCT puts both on the
  line. Two consecutive ball-end mill moves of a raster pass meet like this: each ball cylinder touches the
  other at the corners of the joint, the root on a side generator lands 3.6e-6 from the corner, the section
  ellipse came out in four pieces (two 1.2e-6 long), the micro edges left free edges in BuilderSolid, the
  common of the two moves came out empty and the cut of the plate by both at once removed 92 where the cuts
  one at a time (and Monte Carlo) give 126 (OCCT the same). Now the ellipse ends at the corners
  (`occt-inttools/tests/ff_tangent_corner.rs`) and the two moves keep vol(A) + vol(B) = vol(A | B) +
  vol(A & B) and vol(A - B) = vol(A) - vol(A & B), all valid (`occt-bop/tests/ball_joint_sweeps.rs`). The
  goldens where OCCT's lines hold such duplicates (23 of 3901 ImpImp cases, 5 of 576 IntPatch GeomGeom
  ones) are checked for differing only there. A first attempt that merged the root with the vertex in
  SearchOnBoundaries itself, whenever |F| stays within tolerance between them, collapsed real section arcs
  where an arc runs along a circle of tangency (a sphere and a cylinder of one radius); this rule leaves
  the restriction points as they are.
- intana (IntAna_QuadQuadGeo, cylinder/sphere): the geometric case, where the sphere is centred on the cylinder's
  axis, takes a centre within the tolerance of the axis (the IntPatch tangential tolerance, the faces' own) as on
  it, and the circles are centred on the axis itself. Radii within that tolerance of each other give the one
  circle the two surfaces touch along. OCCT asks for distance 0.0 exactly and for the sphere to be exactly at
  least as wide. A ball-end mill slid along a raster pass meets the next move's ball, centred on the swept
  cylinder's axis only to rounding, along such a circle. OCCT sent that pair to the marching code, which gave a
  section curve of tolerance 4.59. PutPaveOnCurve grew a vertex on it to 4.24, the stick-vertex merge swallowed
  38 vertices, and the multi-tool Cut of the plate by three moves came out invalid (occt-rs before; OCCT gives
  the same curve and only escapes this by which end of the curve it picks). Now the pair gives the exact circle,
  and the Cut at once matches the cuts one at a time (`occt-bop/tests/ball_joint_sweeps.rs`;
  `occt-intana/tests/cylinder_sphere_tolerant.rs`, which keeps centres off the axis by more than the tolerance on
  the general path). With a tolerance of 0 the old exact test applies. The OCCT goldens that fall inside this
  domain are checked with tolerance 0 (`occt-intana/tests/quad_quad_geo.rs`) or counted apart
  (`occt-intss/tests/intss_impimp.rs`, 14 of 1440); `occt-inttools/tests/ff_sampled_analytic.rs` now expects the
  exact arc where OCCT approximated a loop (2.9e-4) and two arcs (8.06e-5) along the same contact.
- bopds (PaveFiller MakeBlocks): a section pave block whose ends lie on an existing ON/IN edge (its vertices, or on
  it within tolerance) is taken for that edge when `IsExistingPaveBlock`'s middle-point test rejects it but the edge,
  end to end, lies on both faces' surfaces and the strip between the section line and the edge (points a quarter,
  half and three quarters across, from seven pairs of curve point and nearest edge point) does too, within the
  section tolerance. Two faces in tangential contact (the boundary circle of a swept cutter's leading face against
  the cutter's corner torus) give a walked line that strays up to 4.5e-4 across the contact while within 2e-7 of both
  surfaces; OCCT then adds it as a new edge beside the circle, the pair bound a sliver face no shell closes, and the
  Fuse of the two tools comes out empty while the Cut of stock by both keeps the swept material as a second solid
  (OCCT 8.0.2: 353414.076, two solids; occt-rs now 353222.699871, one solid, as cutting one tool after the other;
  `occt-bop/tests/tangent_tori.rs::dome_cutter_and_its_turn_cut_at_once`). The edge's tolerance becomes its own
  largest distance from the two surfaces. "Within tolerance" here is the geometry's own (section curve, edge,
  faces), not the tangential tolerance, which grows as faces cross more shallowly: planes crossing at 1e-3 beside
  an arc 1e-5 off one of them keep their own section (`shallow_crossing_beside_an_edge_keeps_its_own_section`).
- bopds: `MakePCurveOnFace` on a surface of revolution, when the generic projection's pcurve comes out more than
  1e-3 (and ten times the requested tolerance) away from the edge, also projects through the meridian: each sampled
  point goes to the basis parameter whose (distance from the axis, height) image is nearest, and to the angle about
  the axis from that basis point's radial direction; 65 Chebyshev-spaced samples are interpolated, and the closer of
  the two pcurves is kept. OCCT loses itself near a parallel along which the surface is singular (the basis curve's
  tangent along the turning direction), e.g. the swung seam circle of a ball-end cutter at its top and bottom:
  `BOPTools_AlgoTools2D::Make2D` gives 8.0 there for an arc lying on the face, the meridian path 1.1e-5
  (`tests/pcurve_on_revolution.rs`). In the 5-axis dome's step-1970 pair this replaces OCCT's 9.47 edge/vertex
  tolerance by 2.05e-2; the result then fails BRepCheck's 2D closure at that vertex (the 0.0198 3D gap of a
  tangential triple point maps to a 0.04 parametric gap at the singular parallel), which OCCT's 9.47 hid.
- fillet (rolling ball, custom path): the station solver may carry a bounded B-spline face past its natural
  parameter range by 4 radii (through the surface's resolution, at most half the range), evaluating the end spans'
  polynomials, as OCCT's walk carries on past a face boundary before the blend is cut at the face where the edge
  ends. Before, the solver was clamped to the natural range and the last station of the 3DBenchy hull's stem and
  transom edges (contacts leaning past the deck cap) found no section; now the three rounds agree with OCCT's to
  4e-8 in volume and area (`tests/benchy_hull_rounds.rs`).
- inttools: the coaxial path (`coaxial.rs`) now also takes a surface of revolution whose basis curve leaves the
  meridian plane (the seam circle of a ball-end cutter, square to its axis, swung about a line across it). Its
  meridian is the image of the basis curve under p -> (|radial(p)|, h(p)), with the basis parameter; it is fitted by a
  C1 piecewise cubic Hermite B-spline through exact values and derivatives, every span checked against the exact image
  at seven interior points to 1/1000 of the tolerance (halved until it passes; refused past 4096 spans or within the
  tolerance of the axis). Crossings found on the fit are refined by Newton on the exact images (kept only when the gap
  shrinks, skipped near tangency), the circle is placed through the exact image, and its pcurve on such a face is the
  exact iso-line v = w with the u origin at the angle of the basis point at w. Fitted meridians that run together (a
  tangent zone, found on samples before the 2D intersector, which is slow on long coincident fits) go to the walk as
  before. OCCT walks these pairs: on the five-axis
  dome a torus face left by one ball-end pass and the swung seam of a later pass meet only along their common bounding
  parallel, tangentially, and OCCT returns eight curves, five out of tolerance by 0.02 to 21.6 mm (a dozen vertices
  then merge into one of tolerance 58, and our faithful port gave an empty result). Here: one circle, tolerance
  2.7e-14. `occt-inttools/tests/ff_coaxial_fitted_meridian.rs` (that face pair), `occt-bop/tests/
  coaxial_off_plane_meridian.rs` (closed-form volumes of the turned off-plane half disc against the torus it touches).
- bopds: the pave filler checks, as its last step, that each section edge ends where a section can end
  (`PaveFiller::check_section_ends`, pave_filler_section_ends.rs). A curve where two faces cross runs until it leaves one
  of them, where a boundary edge of that face crosses the other face, so its end is on a split of that edge, on an edge
  in the face, or on another section edge. An end that is a loose vertex in both faces although it lies ON one face's
  boundary in that face's (u, v) means the junction was lost: typically an input edge farther from its face than its
  tolerance (OCCT's checker: InvalidCurveOnSurface), so the section stops at the boundary curve in (u, v) while the edge's
  own crossing vertex is elsewhere in space. OCCT builds faces with open section chains and reports success; here the
  filler adds the error `SectionEndsInsideFaces` and the operation is not done. Loose ends inside both faces (tangent
  faces leave sections in fragments) are left alone. The builders now also merge the filler's errors and warnings into
  their report, as OCCT's `GetReport()->Merge` does. tests/section_ends.rs: a drum's sweep 2e-6 degrees off edge-on
  (OCCT: done, nothing cut), the same prism after `BRepLib::SameParameter` (119.999992985, as OCCT) and the 1e-5 control.
- intss: `IntPatch_ALine::ComputeVertexParameters` (`aline.rs`) merges two vertices whose curve
  parameters lie within `PCONFUSION` (`1e-5`) only if their 3D distance is also within
  `max(v1.tol + v2.tol + tol, 2 * PCONFUSION * avg_speed)`, where `avg_speed` is the line's chord
  length divided by its parameter span (computed lazily). OCCT checked only the 1D parameter
  difference; near an `IntAna_Curve` turning point where `|dP/dθ| → ∞` (a cylinder meeting a sphere
  near a generatrix), two distinct boundary crossings 3–4 µm apart in space lay `6.7e-6 < 1e-5`
  apart in parameter, so OCCT collapsed them onto one vertex and `LineConstructor` dropped the
  bridging section curve. Companion to the `ALineToWLine::MakeWLine` departure above; all `occt-intss`
  golden cases stay bit-identical. tests: `occt-inttools/tests/ff_aline_turning_vertices.rs`,
  `occt-solidsweep/tests/ball_path.rs` (`overlapping_raster_valley_passes_cut_cleanly`).
- intss: `ALineToWLine::MakeWLine` treats a vertex as "here" (`prm_tol = 1e-4 (lpar - fpar)` away in the analytic line's
  parameter) only if it is also close in space: within 1e-4 of the line's chord length, sampled at the WLine's point
  count. OCCT tests the parameter alone; where the parameter turns slowly (a cylinder/sphere section running along the
  cylinder) two vertices 2e-4 apart in it were 0.034 mm apart, OCCT put no point between them, and the chord's pcurve left
  the face, so the section was dropped. Only vertices ahead of the current parameter are judged in space; behind it,
  OCCT's test stands. tests: occt-inttools ff_sampled_analytic (`sampled_analytic_fast_stretch_gets_points`), occt-bop
  tangent_tori (`raster_sweep_starting_in_its_own_cavity`: Common 30.984055 without a fuzzy value; OCCT gives 0, and
  30.984221 with fuzzy 1e-3).
- fillet: `MakeFillet::set_variable_section(ic, VariableSection::Envelope)` makes a variable radius the envelope of
  its rolling balls. The balls are OCCT's (`BlendFunc_EvolRad`: radius r(s), centre r(s) from both faces in the plane
  square to the spine at s), but OCCT's surface is their circle in that plane, which the balls cut through once r
  varies. For a radius linear along a straight edge between two planes the envelope is the right circular cone with
  its apex on the edge where r = 0 and its axis the line of centres; it touches the planes along the same lines, so
  only the middle weight of the section `(T2, E, T1)` changes (`envelope_section_weight` in `rolling_ball.rs`).
  Other edges and laws are refused (`NotImplemented`). The default stays `SpineNormal`, OCCT's.
  tests/section_blends.rs checks fillet/spherical-octant-variable-round's closed form at 1e-9.
- fillet: `MakeFillet::add_section(section, d1, d2, edge, ref_face)` blends an edge with a non-circular section,
  which OCCT cannot make (its `ChFi3d_Rational`, `QuasiAngular` and `Polynomial` are three approximations of the
  same circular section). `BlendSection::{Conic { rho }, Elliptic, Curvature, Bezier { poles, weights }}` in
  `chfi3d/blend_section.rs`: a rational Bézier in contact coordinates `(a, b) -> corner + a·d1·w1 + b·d2·w2`,
  running from its contact with `ref_face` at `(1, 0)` to the other at `(0, 1)`. That map is affine, so tangency
  (and zero end curvature, for `Curvature` and any Bézier whose first and last three poles are collinear) holds for
  every dihedral angle and pair of setbacks; `Elliptic` is the affine image of the circular round (middle weight
  sin(θ/2)), so with equal setbacks it is the round of radius d·tan(θ/2). Built like the general builder's
  straight-edge and circular-edge tools, the profile swept along a straight edge between two planes or revolved
  about the axis of a circular edge between two surfaces of revolution; other edges are refused
  (`NotImplemented`). tests/section_blends.rs checks closed forms (and add_radius at 120°), at 1e-9.
- bop: BOPAlgo_WireSplitter's test that a path has come back to a vertex of a closed (seam) edge on the same side
  takes the vertex's u and v tolerance at the vertex: the larger of the surface's resolution (OCCT's
  UTolerance2D/VTolerance2D, for a cone the resolution of its widest iso) and the tolerance over |dS/du|, |dS/dv|
  there (`uv_tolerance_2d_at` in `wire_splitter.rs`). Where a section ends 5e-6 beside a seam vertex of a cone and
  the vertex's tolerance grows to take it, OCCT finds the vertex reached 5.6e-6 off in u, more than twice the
  resolution of the widest iso (3.3e-6) though well inside the vertex's tolerance where it sits (6.9e-6): the loop
  through it is never closed, its edges are left over (BOPAlgo_AlertFaceBuilderUnusedEdges) and that region of the
  cone is lost. swept/cone-spun-about-a-line-through-it: OCCT's common of the cone with piece 4 is empty; the port
  gives 0.3476 and the fused sweep 288.4950564 (reference 288.495056967). Nothing OCCT finds closed stops being
  closed, and the two sides of a seam stay a period apart. tests/wave2_missions.rs scale_cone_spun_10x checks both
  scales.

- feat: LocOpe_Pipe keeps the last plane face of a profile edge whose plane faces lie on different planes (OCCT
  drops it: the pipe is open and BRepFeat_MakePipe's Boolean comes out empty, e.g. a rib along an L), and orients
  the faces it merges in the reference face's frame (OCCT reverses the edges of a face lying the other way round
  and tests `Plref.Direct()` for `Pl.Direct()`, giving a merged face of negative area). goldens/feat_pipe.json
  records OCCT's empty result; tests/feat_pipe.rs checks the port's exact volume and area.

- feat: LocOpe_CSIntersector takes IntCurvesFace_Intersector's line path where OCCT hands over a curve adaptor; the
  same analytic code on plane/cylinder/cone/sphere/torus, a different seed (same roots) on other surfaces. No golden
  has such a face.
- bop (bench/a3): BOPTools_AlgoTools::IsInternalFace trusts the angle test at the first edge the face shares
  with two faces of the solid. A split face is all in or all out, so the port reads every such edge and, if
  their answers differ, classifies the face by a point (OCCT's own fallback) instead. Where two sweep pieces of
  a ball overlap in a strip 1e-4 thick, their cylinders both tangent to the ball, one short edge among those
  near-tangent faces said out where three said in; the strip then stayed with the wrong piece and a 26.5 mm³
  solid inside the tools survived a multi-tool Cut (OCCT 8.0.2 too: 349.463 for 322.937,
  `raster_sweeps_sharing_a_ball_cut_at_once`). When the edges agree nothing changes. Not yet: the same
  near-tangency fools every edge of a face at once when a piece's start sphere lies on the cavity an earlier
  ball cut left (Common 0 for 30.98, both kernels); the angle test has no noise bound there.
- prim (bench/a3): BRepSweep_Translation::DirectSolid orients a prism by the normal at the middle of the
  face's UV box, which can lie off the face: a half sphere cut through its centre across the seam has the
  whole period for its U bounds, the middle falls on the other half, and OCCT 8.0.2 returns the prism inside out
  (BRepCheck passes it; a ball-end mill's sweep piece, volume −71.546, which a Cut then treats as the whole
  space outside it). When the face's boundary does not wind round that middle (sampled pcurves), the sign of
  the volume swept, `v · ∫ n dA` with the vector area ½∮ p × dp, decides instead. Prisms of faces whose middle
  is on them are unchanged (prim_prism goldens bit-identical); `occt-prim/tests/prism.rs`
  `prism_of_a_face_whose_uv_middle_is_off_it`. The revolution sweep keeps OCCT's rule.
- prim (58f7be5, bench/a4): `canonical_extrusion` makes the extrusion of a Bezier or B-spline curve a plane when
  the curve lies in a plane holding the direction (every pole within `CONFUSION` of it) and runs across the
  direction without turning back; OCCT's GeomAdaptor_SurfaceOfLinearExtrusion keeps every such extrusion a
  SurfaceOfLinearExtrusion. Kept because `fillet/bezier-dome-one-edge` (a column cut from a Bezier patch, its
  side to fillet) needs the plane: with OCCT's rule it is refused. The plane is built from the poles (through
  the first, `d` and the pole furthest from that line; x along the curve's progress across `d`, normal that ×
  `d`), no longer from the curve's tangent at its start: a profile piece of a drum's end shadow seen almost edge
  on (an ellipse 2.3e-7 wide, `swept/drum-pushed-aslant-through-plate` at seed 15's sizes) starts square to its
  plane, the plane through that tangent stood square to the piece, and the slot failed the B-rep check. A
  curve spread across `d` by `CONFUSION` or less stays an extrusion. `occt-prim/tests/prism.rs`
  `prism_of_a_spline_turning_sharply_at_its_start`; prim_prism goldens unchanged (the same 37 known failures).
- brepalgoapi (PR #1): `build()` after `new()` does not run the boolean a second time (`Built::holds` in
  `algo.rs`, `boolean_op.rs`, `section.rs`). OCCT reruns it on arguments whose tolerances the first run raised;
  `integration/nist-ctc-05` gets 729 STEP edges instead of 725 and a 1.2e-12 volume difference. No golden covers it.
- inttools (PR #1): `bean_face.rs` widens each edge's boxes by that edge's own tolerance (OCCT keeps the first
  edge's). No golden covers it.
- parallel (PR #1): loops in booleans, meshing and section lines run on every core by default (`OCCT_THREADS`
  caps it; 1 = OCCT's serial order). Same output on 1 and many threads; peak memory is higher (brep-bench sum of
  peaks +19%), so a server embedding the kernel should set `OCCT_THREADS`.
- mesh: `range_splitter.rs` sizes a torus face's U grid from its real largest distance to the axis,
  max |R + r cos v| over the face's V range, not from R. A narrow patch at the axis of a spindle torus (radii
  323 m, patch 0.03 mm, from an Onshape -> HOOPS Exchange STEP) got ~16 million U steps and never finished, in
  OCCT 7.9.3 and 8.0.2 alike; faces whose V range includes v = 0 mesh exactly as in OCCT. Thrivima's own OCCT
  build carries the same patch.
- inttools: `coaxial.rs` intersects two faces turning about one axis (at least one a surface of revolution with
  a plane meridian; the other a surface of revolution, or a coaxial plane, cylinder, cone, sphere or torus) on
  their meridians with `Geom2dInt_GInter`, and returns the parallels through the crossings as exact circles with
  iso-line pcurves. OCCT walks such pairs as free-form surfaces; where the meridians agree to high order the walk
  finds nothing and the faces come back unsplit (`tangent/annular-dies-crossing-at-equal-curvature` lost 5.8% of
  its volume without the meridians split by hand). A cluster of 2D roots in a high-order contact is one contact:
  a change of sign of the meridians' separation across it is a crossing (bisected), none is a touch and is left
  out. A tangent zone (meridians coinciding over an interval) still goes to the general intersection.
  `occt-bop/tests/coaxial_revolutions.rs`.
- offset: `MakeThickSolid::make_closed_hollow_by_join` hollows a solid with no opening (the solid less its inner
  parallel body, a closed cavity). OCCT has no such operation: its `MakeThickSolid` with no closing faces returns
  the offset shape alone, and occt-rs keeps that. `occt-offset/tests/closed_hollow.rs`.
- offset: `MakeThickSolid::make_thick_solid_by_simple_both_sides` thickens a sheet to both sides at once (the
  sheet moved by `-below` without walls, then thickened by `above + below` with the simple algorithm). OCCT's
  thickening goes to one side only. `occt-offset/tests/thicken_simple.rs`.
- offset: `BRepOffset_MakeSimpleOffset` builds the wall between an edge and its offset that are arcs of coaxial
  circles on the exact cylinder or cone through them, as `BRepOffset_MakeOffset::MakeMissingWalls` does, where
  OCCT's simple algorithm rules a B-spline (a thin slab's volume was off by 1e-5 of itself through the ruled
  wall's pcurves). It also thickens a closed shell into the solid between the shell and its offset (the larger
  the boundary, the smaller the cavity, checked by classification), where OCCT returns
  `ErrorInvalidNbShells`. `occt-offset/tests/thicken_simple.rs`.
- offset (general engine, `engine/loops.rs`): the loops of a face cut by its sections are closed into faces
  by `BOPAlgo_BuilderFace` in place of `BRepAlgo_Loop`'s wire walk and `BRepAlgo_FaceRestrictor`. A hole that
  lies inside another hole of the same face is then left out of it, as OCCT's `TopOpeBRepBuild_WireToFace`
  does (it goes to a face of its own, which no closed shell takes). Same faces as OCCT on every golden of
  `occt-offset/tests/engine_arc.rs`.
- offset (general engine, `engine/tool.rs`): `BRepOffset_Tool::Inter3D` does not glue a section in several
  pieces on a pair of non-elementary surfaces into one edge (`AssembleEdge`); the pieces are kept. The
  pcurves of a section are made by `BOPTools_AlgoTools2D::MakePCurveOnFace` in place of `ProjLib`.
- offset (`BRepOffset_Offset`, `offset.rs`): a cone face whose offset passes the cone's apex is cut at the
  apex. OCCT keeps the face's whole (u, v) range on the moved cone, so the part past the apex lies on the
  other nappe, turned inside out, and the shell stays open there (OCCT 8.0.2 gives an open two-face shell for
  a ball-tipped cone shrunk past its tip). The side past the apex is the one where the moved surface's normal
  opposes the face's; the edges lying wholly past it (parallels only) shrink to one degenerated edge at the
  apex, the generatrices crossing it end there, as OCCT builds a face that had a degenerated edge; a face
  whose other edges cross the apex is refused. The degenerated edge is not shared with tangent neighbours.
  Exact to 1e-15 against the closed form: `occt-offset/tests/engine_arc.rs`. This also lets `MakeThickSolid`
  shell a ball-tipped cone open past its tip. OCCT 8.0.2 fails there with `BRepOffset_UnknownError`: its open
  offset shell (the cone's top circle moved onto the other nappe) is dropped by `SelectShells`, and no offset
  face is left. Checked in `occt-offset/tests/engine_caps.rs`, exact to 1e-15 against the closed form.
- offset (general engine, `engine/loops.rs`, caps): `BRepOffset_MakeLoops::BuildOnContext` closes the loops of
  each closing face with `BOPAlgo_BuilderFace`, as `Build`/`BuildFaces` do, in place of `BRepAlgo_Loop`, so there
  is no vertex substitution (`myVerVerMap`) to replay. `ToContext`'s map, which OCCT walks in hash order, is
  walked in insertion order; its entries are independent. Same faces as OCCT on every golden of
  `occt-offset/tests/engine_caps.rs`.
- brepfill (new operations, no OCCT counterpart): `DevelopableLoft` builds the convex hull of two planar convex
  sections, each point joined to the points of the other section that share a supporting plane. `ThruSections`
  (edge to edge) stays OCCT's and unchanged. Each section is first normalised: collinear lines and co-circular
  arcs are merged, and the caps are rebuilt from the new edges. `LoftWithGuides` uses Coons patches (two sections)
  or Gordon surfaces (more than two), not `GeomFill_Coons`. Rational sections and guides are approximated as
  polynomial B-splines within the tolerance, and guides are reparametrized piecewise-affinely (C0). Both are proved
  against closed forms in `occt-brepfill/tests/{developable_loft,loft_with_guides}.rs`.
- offset (new operation, no OCCT counterpart): `minkowski_sum` is the exact sum of convex solids bounded by planes,
  cylinder patches and sphere patches, built from the Gauss-map overlay. It is proved against closed forms in
  `occt-offset/tests/minkowski.rs`.
- prim (new primitive, no OCCT counterpart): `MakeEllipsoid` is OCCT's `BRepBuilderAPI_GTransform` of a sphere, so
  it is exact and has OCCT's topology. It is checked against the volume, inertia and Carlson-integral area in
  `occt-prim/tests/ellipsoid.rs`.
- offset (general engine, intersection join, `engine/inter_join.rs`, `inter2d_join.rs`, `extent.rs`): `TrimEdges`
  builds neither `anEdgesOrigins` nor `theETrimEInf` (used only by the planar splitting mode, not ported);
  `ContextIntByInt` and the caps' history are skipped (the engine has no caps); `EnlargeGeometry` keeps only the
  arguments of its ported branches, so the degenerate-iso flags given to `MakeFace` are false; `MapVertexEdges`
  walks vertices in insertion order where OCCT walks a hash order (each vertex's result is independent);
  `Inter3D` is `tool::inter3d` (no reference faces, the `AssembleEdge` departure above); where OCCT would read
  through a null pointer (`RefEdgeInter` with several vertices left and no reference vertex, an empty
  `Analyse::Descendants`, an extended edge without vertices re-bounded) occt-rs returns a construction error or
  skips the step. `tool::is_inf` compares with OCCT's `THE_INFINI` (it compared with 1.8e100, so it was never
  true). Same as OCCT on every golden of `occt-offset/tests/engine_inter.rs`.
- offset (general engine): a run whose every shell is open (dropped by `SelectShells`) is `NotDone` where
  OCCT reports done with an empty shape.
- offset (general engine, `engine/loops.rs`, `drop_enclosing_areas`): two loops of one sense on a face, one
  inside the other (a moved floor's own boundary circle and the circle where the moved wall cuts it), make two
  faces one over the other in `BOPAlgo_BuilderFace`. `TopOpeBRepBuild_WireToFace` (class forced, the loops in
  the order `BRepAlgo_Loop` walks them) puts the inner loop, when it comes after the outer one, in the outer
  loop's area and takes out the outer loop; so the face around another is left out when its boundary holds an
  earlier edge, and both stay otherwise, as in OCCT. This is OCCT's behaviour, kept, not a departure; it is
  listed with the BuilderFace departure above because it is how that departure is brought back to OCCT's
  faces. Same as OCCT on the three cups of `occt-offset/tests/engine_walls.rs`.
- offset (general engine, `MakeMissingWalls`, `merged_wall`): an edge of a thickened sheet's free boundary
  whose face's offset turned inside out (`BRepOffset_Reversed`: a bend thickened past its radius) gets no wall
  of its own; it and the edges on either side of it, whose offsets Inter3d cut where they meet, get one planar
  wall. OCCT builds the edge's wall to the inside-out face's edge, a wire that crosses itself, and leaves the
  shell open (497.705…, invalid, for the bent flange thickened by 3); occt-rs gives the closed form
  8(59 + π), 9 faces, valid. A closed contour is started on an edge that has a wall so that no such run is cut
  by its start. `occt-offset/tests/engine_walls.rs`.
- offset (`MakeOffset`, thickening): when the engine with the faces joined to their neighbours only (Inter =
  false) gives no valid solid, it is run again in its complete intersection mode (Inter = true), which cuts
  every pair of offset faces. OCCT returns the first result: two shells, not a solid, for a cup thickened past
  its bend. `occt-offset/tests/engine_walls.rs`.
- offset (`BRepOffset_Offset`, `Offset::init_collapsed`; engine `make_offset_faces`, `wall_to_point`): a face
  whose offset surface shrinks to nothing (`BRepOffset_Degenerated`: a sphere moved to its center, a torus's
  tube to its center circle, a cylinder to its axis) gets no face. OCCT builds one on a `Geom_OffsetSurface` of
  the degenerate surface, leaves it out, and keeps its edges, which are no curves to build on: an open shell
  for a hemisphere thickened to its center, not done for a rounded puck shrunk by its rounds. Here each edge's
  image is what the move makes of it (a point, as a degenerated edge, or an edge on the collapse curve with the
  edge's parametrization), coincident images are one shape, such faces are made before the others so that
  their neighbours share those edges, and a free-boundary edge collapsing to a point gets the planar wall
  through it and the point. Exact against the closed forms (half ball, the cylinder of the puck, a half rod):
  `occt-offset/tests/engine_collapse.rs`.
- offset: `api::move_cavity_wall` moves the wall of a cavity (a bore through the solid, a ball- or ring-shaped
  pocket) bodily by a vector, its neighbours trimmed or extended to it and the space it left closed over, the
  wall breaking out through the solid's side if it goes that far. OCCT moves faces only along their normals
  (`SetOffsetOnFace`), which changes a bore's radius. The solid is taken as the filled solid (defeaturing) less
  the region the wall's surface encloses; that is checked by recutting in place before the move, and a wall that
  fails it (a blind bore, an outer face) is refused. `occt-offset/tests/move_cavity.rs`.
- fillet (bench/a3): `MakeChamfer::add_variable(on_f, on_other, e, f)` is a chamfer whose two distances vary
  linearly along the edge, which OCCT does not have (its chamfers are constant). It is built with straight
  sections, exactly (a bilinear patch) on a straight edge between two planes and as a ruled B-spline between
  its two rails (fitted to about 1e-9 relative) on an open circular edge between a plane and a coaxial
  cylinder; any other edge is refused.
- fillet (bench/a3): the exact axisymmetric chamfer (coaxial planes, cylinders, cones, spheres) builds a
  chamfer whose distance reaches a face's far end within the confusion tolerance (a flat face to its centre, a
  bore down its whole length, a distance-angle bevel onto a ball's pole) by removing that face from the
  meridian; OCCT's ChFi3d refuses or fails such chamfers. Its distance-angle bevels are exact cones, where
  OCCT's `AddDA` fits a B-spline.
- fillet (bench/n5): concave constant-radius rounds that meet at sharp corners are built together as one network
  (`chfi3d/corner_network`): two rounds crossing over a convex edge that stays sharp (OCCT's
  `ChFi3d_Builder::PerformTwoCornerbyInter`), three around one ball (`PerformThreeCorner`), rounds ending on a third
  face (`PerformIntersectionAtEnd`) and edges in line, with a seam of the shared face ending at the corner or not. The
  faces around are retrimmed along the contact and crossing curves; no Boolean takes part, since two such rounds touch
  their common face, and so each other, where their crossing starts (fused tools left their flat ends and an overrun
  there: the six top roots of NIST CTC-05 came out 2.9 mm³ and 59 mm² wrong, and valid). Differences from OCCT:
  - a round is the cylinder or torus it is, or else a cubic skin through exact arcs of its ball, halved until it is
    within 1e-9 of the ball's envelope at every mid-span (refused past 1e-7); OCCT approximates to its own tolerance.
  - the crossing is solved on the two balls' contacts with the faces, not on the approximated surfaces. At its start
    the surfaces are tangent, so an error e of a surface moves their crossing at the arc parameter t by about e/t.
  - where one round's far contact is reached first, that round's far face is carried on past the sharp edge and bounds
    the other round up to that edge, as in OCCT.
  - results are checked and refused rather than returned: curves against their surfaces (1e-6), the loops of every
    changed face against crossing each other, turning over or swallowing a hole, the rounds against every other face of
    the solid whose box they meet (by intersection). Also refused, each with its reason: rounds crossing at less than
    0.01 rad, a round that ends where the face there does not cut across it, faces that end (a B-spline's bounds)
    before the corner is closed. A corner between planes that is refused goes on to the older mitred tools.
  - not built: different radii at a corner, a rounded convex edge at it, a sharp concave edge at it, more than three
    edges besides a seam of the shared face. Between planes the older tools go on taking these; where one of the
    rounds rests on a curved face they are refused.
  Exact references, not OCCT's: NIST CTC-05's six top roots dV 2281.662309685, dA -688.680018401 (1.4e-8 and 5.7e-10
  of the change off), all seventeen roots at once dV 12674.316647403, dA -3935.309538159 (2.5e-9, 9.7e-11), a small
  bar with a roof 8 degrees from flat, a 60-70-50 degree wedge, a pocket with leaning walls.
  tests/nist_ctc_05.rs, tests/corner_network.rs; quadrature in tests/data/{nist_ctc_05_corners,roof_rounds}_exact.py.
- fillet (bench/a1): constant-radius rounds along edges in line, concave or convex, whose faces change from edge to
  edge (a rim whose top and whose walls are each several smooth faces) are built by the same network: one ball goes
  along them all. Its contacts pass the smooth edges beside the chain at two places; between them the ball rests on
  the next face at one side only, and that stretch is a round of its own (OCCT splits its `SurfData` there). Convex
  chains are rounded as the concave ones of the solid turned inside out. A chain round one flat face stays with the
  exact tangent-chain tools, and one the network refuses goes on to the older tools as before. Curves are fitted by halving only the spans that are off (at most 4 : 1 between neighbours), so a
  wall that is a C2 spline (its curvature's slope jumps at the knots) is met to 1e-9 with a few short spans. Before
  this such a chain was refused ("rolling-ball curved edge no longer present on solid") or came out invalid. A chain
  along a spline wall is within 1e-6 of quadrature where OCCT 8.0.2, at any `SetParams`, stays 1.1e-3 off
  (4.100579 against 4.099506). tests/tangent_chains.rs, tests/data/tangent_chains{.cpp,_exact.py}.
  Three more things the network does since:
  - a round's contact that leaves its face over a smooth edge away from the round's ends goes on to the next face, and
    back where it comes back (OCCT's walk changes faces there too). The face it left may fall in two. Rounds along one
    flat face take the network as well when they do this: the tangent-chain tools rolled on along the flat face's plane
    and gave a valid solid that was wrong (a half post near a plate's rounded rim: 2.173235 where quadrature and
    OCCT 8.0.2 give 2.171832, and now ours). A round that goes aside is refused rather than sent on to those tools.
  - a single edge between two curved faces is rounded by the network too, so its surface is within 1e-9 of the ball's
    envelope and tangent to its faces to 1e-8 rad (the older rolling-ball step left up to 1e-3 rad, and a second round
    across it then found corners where there are none).
  - a ball may roll on past the end of a B-spline face by four radii on its end spans' polynomials, as the older step
    does since the 3DBenchy hull; a face that would itself have to grow past its surface is refused.
  - corners of convex edges are built here too when one of their faces is curved (between planes the older tools round
    them exactly). They were refused ("rolling-ball curved edge no longer present on solid", "boolean cut failed").
  - a round may end in a point, where its two faces and the one it runs out on are tangent: two rounds of a pocket's
    floor meet in a mitre, and the round up the pocket's corner goes on down the mitre until it is no more. The last
    ball is found where the two faces share point and normal (their edge is known too badly there), and the round's
    face closes with a degenerated edge. This was refused ("degenerate rolling-ball arc angle").
  - the check that a round takes away or adds something measures the changed faces to 1e-9 when the quick volume says
    it does not: that is off by 1e-4 of the part on trimmed splines, more than a small round is worth.
  - a ring round one flat face goes to the older exact steps only when its edges are lines and arcs; one with elliptic
    corners (a leaning post under a plate) is built here. It was refused ("closed rolling-ball loops with > 2 split
    edges"), as was any ring next to a face whose surface is placed inside the face (a Boolean leaves a prism's moved
    cap so): such places are now baked in first, like those of the faces themselves. Edges of the solid not marked as
    running along their curves on the faces at the same parameters are made to first, as a Boolean does.
  - a ring round a narrow face may swallow it: where the smooth edges at the face's other side are nearer than the
    ball's contacts would be, the ball is followed on the faces beyond it, all the way round, and the face is no more
    (a lid's lower edge, the lid hardly standing out over a post with a round under it). Its contacts change faces in
    turn at either side; a ring that would swallow only part of the face is refused. It was built as if
    the face went on, valid and wrong (2.1968 less). Against a closed form 1.063352966 (OCCT 8.0.2 1.063270711), on a strip of uneven width against
    quadrature 1.348992226 (OCCT 1.348658525), within 1e-7. tests/swallowed_face.rs, tests/data/swallowed_face*.
  Exact: a mitre's crease takes 0.436655316 (quadrature; OCCT 8.0.2 0.43856), a drum over a floor and a ramp with all
  edges rounded has 3290.513243 (Steiner's formula; OCCT 3290.5156), the ring round a post with elliptic corners adds
  12.290011494 (Steiner; OCCT 12.290011163), all within 1e-7. tests/fading_rounds.rs,
  tests/data/fading_rounds{.cpp,_exact.py}.
- brepfill (bench/a3): `developable::developable_surface(c1, c2, from, to, tol)` builds the developable surface
  ruled between two curves (each ruling where one plane touches both), which OCCT does not have (its
  `ThruSections` joins equal parameters). The relation is traced by pseudo-arclength continuation and the
  rails interpolated to `tol`; the oloid's quarter comes out with its area π r² to 1e-10.
- inttools (bench/a3): where two faces are tangent (a bull-nose plunge beside the groove another left: the flat
  end touching the floor at one point, the corner tori sharing a tube circle through it), the walk along their
  intersection runs into a face edge short of the vertex the curve ends at, up to 0.04 away, and OCCT 8.0.2 then
  splits the faces wrong: its Common of the two is 0 (590.04 is right). `snap_tangent_wline_endpoints`
  (`face_face.rs`) also moves an end that stopped on an edge to that vertex, and fills the gap with points on
  both surfaces spaced like the walk's last step, each checked within the snap tolerance (no snap if one is
  not); it keeps the surfaces' own periods across a seam. Common and Cut come out valid and summing to the
  block (`occt-bop/tests/tangent_tori.rs`). Around such a touch three more things are done: a walk that ends on
  a closed surface's seam where no other goes on is carried on from the seam's other side
  (`carry_on_over_seams`; the piece past it can be shorter than the search's mesh); an end is also moved to
  where the two faces' boundaries cross, found exactly, and a walk that notes both boundaries separately there
  gets the one point (`gather_at_crossings`); and `exact_section.rs` lays the section up to and into the touch,
  where its direction comes from the difference of the two second fundamental forms. Where both seams meet, the
  wire is no longer self-intersecting (OCCT's is, with a Common 3e-6 short). Not yet: where the touch lies
  within about 0.01 rad beside, not on, the seams of the groove and the blank, and the tori are less than some
  1e-2 into each other, the Common can still come out empty.
- inttools (bench/a3): `clean_tangent_zones` (`face_face.rs`), after the walk and before `LineConstructor`. On a
  stretch where the two surfaces are tangent the section runs inside a crescent between the faces' boundary arcs
  that is narrower than the walk's accuracy (about `tol / sin θ` across the curve), so the walk records a
  crossing of one face's arc a little before the point where the section really leaves that face, at the line's
  end on a face vertex or at the other face's crossing; `LineConstructor` then drops the short stretch between,
  and the curve stops short (a sliver, or the tool's region left as a separate solid). Such a crossing is dropped
  when the stretch on its other side is inside both faces, the surfaces are tangent (sin θ < 0.05) at it and at
  the next vertex, and every walk point up to that vertex is inside the crossing's face or nearer its boundary
  than `tol / sin θ` (capped at 1e-2). At a tangent end, the point before the end is also dropped while the last
  step is under half the previous one and the walk kinks there (its turn per unit length 100 times the one
  before; a smoothly turning section whose steps shrink toward a high-order contact keeps its points, or
  swept/cone-spun's fuse of the cone and piece 3 came out 1e-4 off): the approximation, which only passes through the points, otherwise
  overshoots the end along the common tangent and turns back, a hook within tolerance of both surfaces whose
  pcurve crosses the face boundary touching the section there. Cases: a groove cut in two half turns with a
  plunge 1e-4 out on the seams (Common was 0 with an invalid Cut; now 1.3e-6 from the quadrature), and the
  five-axis-dome block before its 59th cut (self-intersecting wire), both in `occt-bop/tests/tangent_tori.rs`.
  OCCT 8.0.2 is valid on both (on the first its Common is 1.0e-6 short, ours 1.3e-6): its walk happens to stop
  short and it grows the vertex tolerances to reach.
  Both passes (this one and `snap_tangent_wline_endpoints`) touch only walked lines: a line IntPatch samples
  from an analytic curve (`ImpImp`, through ALineToWLine) has exact points, closer together on purpose where
  the curve turns, and thinning them there made the approximation ten times looser than OCCT's (a ball's sweep
  cylinder tangent to the ball at its end: 3.2e-3 for 2.9e-4) and left a stray solid in a multi-tool Cut
  (`occt-inttools/tests/ff_sampled_analytic.rs`, `raster_sweeps_cut_at_once_leave_one_solid`); on such lines
  the port now matches OCCT exactly.
- bopds (bench/a3): `PerformNewVertices` (`pave_filler_3.rs`) propagates each new vertex lying on a pave
  block that belongs to a common block to the other pave blocks of that common block, leaving `ComputeVE`
  to check whether the vertex actually lies on each edge. OCCT 8.0.2 puts the vertex on the pair's own pave
  blocks only: when a third edge meets a common block in its interior (a disc turned about an upright line
  through its rim, where the turned rim touches the start rim at the axis on the meridian shared with the
  swept face), the common block splits on one side and comes apart, leaving the flat face with an unsplit
  2-edge rim, one revolution face with a 4-edge wire doubling back along the meridian, and a
  `SelfIntersectingWire` when the rim is nudged by 1e-8. Regression test:
  `occt-bop/tests/common_block_vertex.rs`.
- gprop: `volume_properties_full` (`vinert_full.rs`, not a port) computes the volume, centre and matrix of
  inertia in one adaptive Gauss–Kronrod pass. `volume_properties_gk` stays bit-identical to OCCT's
  `VolumePropertiesGK`, so the departures are those of the new function against OCCT's rule:
  - **one error test for all ten values, each against its own scale.** `BRepGProp_VinertGK` integrates each
    value in its own pair of adaptive loops, stopping on an error relative to that value. The first moments and
    products of inertia cancel across a face, so their test never passes and every span runs to the iteration
    limit. OCCT 8.0.2 takes 57 s for the centre and inertia of a block slotted by a sliding ball, against 47 ms
    for its volume. Here each error is measured against the face's unsigned integral times the body's size
    (bounding box) to the moment's order: 44 ms against 22 ms for that block.
  - **the outer integral is split where the boundary crosses a V knot of the surface**
    (`GFace::v_knot_crossings`). At a C0 knot the inner integral jumps. OCCT's rule then reports convergence on
    values up to 1e-3 off, at any tolerance: golden shapes `bsurf_face8`, `bsurf_face11`, `bsurf_natural8`,
    `bsurf_natural9`, `bsurf_natural11`.
  - 15 to 21 Kronrod points per piece instead of as few as 5.
  - **split only at knots of continuity C2 or less, not at every knot** (`GFace::u_pieces`, `t_pieces`).
    OCCT splits both integrals at every knot of the surface and of the boundary's pcurves, so the cost grows with
    the knot count whatever the tolerance: a fitted envelope (brep-bench `swept/tumbling-torus-full-turn`, 44
    degree-7 faces with up to 569 × 277 simple knots) took 53 s. Across a C3 or smoother knot the integrand
    (first derivatives) stays C2 and the spans follow the tolerance; across a C2 knot it is only C1 and the
    Kronrod estimate passes values 5e-9 off (golden `bsurf_natural4`), so those stay breaks.
  - **every face may spend its share of the body's error** (`vinert_full::Budget`): `eps` times the body's
    rough unsigned integral, over the face count, however small the face's own. A sliver face whose cone is
    nearly flat otherwise asks for an error below what its integrand can show and runs every span to the
    iteration limit (three faces of that envelope: 110 s once the knot splits were gone).
  - B-spline surfaces are evaluated on their own spans, not through the adaptor's one-span cache, which nodes
    across hundreds of knots rebuild at almost every point.
  The same integration gives `surface_properties_full` (area, centre and inertia; `surface_properties_eps`,
  OCCT's adaptive rule, has the per-value loop and took 35 s on that envelope). On it now: volume 1.2 s, surface
  1.4 s at 1e-9, both within 2.5e-11 of a 1e-11 run; at 1e-7, 0.55 s. Measured against adaptive Gauss at 1e-12
  on 213 golden shapes, all ten volume values agree within 5.2e-10, in 0.13 s (OCCT's rule: 0.6 s for the
  volume alone); the surface values on 216 within 1.6e-11. `occt-gprop/tests/full_props.rs`, which also checks
  that 300 × 150 inserted knots cost what the shape costs (4 ms against 2.5 ms; 19 s split at every knot).

- **STEP reader projection, collapsed patch sides, seam re-chaining, and tilted plane-curve fallback**
  (`occt-shapefix/src/project_curve.rs`, `occt-io/src/step_read.rs`, `occt-topo/src/brep/tool.rs`, `occt-check/src/edge.rs`):
  - Full port of OCCT 8.0.2 `ShapeConstruct_ProjectCurveOnSurface` (oracle `oracle/shapefix_project.cpp`,
    732 curves across 11 surface kinds in `goldens/shapefix_project.json`, `occt-shapefix/tests/project.rs`),
    replacing a shortened chord-length fallback that misprojected trimmed STEP B-spline faces.
  - `step_read::build_wire_and_pcurves` runs `ShapeFixWire::fix_degenerated()` on non-planar wires so open
    B-spline patches with collapsed sides get degenerated UV edges, and re-chains periodic non-seam edges when
    the seam sanity check swaps `pc1`/`pc2` (eliminating 2π UV jumps).
  - Departure in `occt-topo::brep::tool::curve_on_surface_sl` and `occt-check/src/edge.rs`: where
    `occt-extrema`'s `ProjLib_ProjectOnPlane` returns `NotImplemented("PerformApprox")` (e.g., a slightly tilted
    circle on a plane with `KeepParametrization = true`), falls back to an adaptive C1 cubic Hermite 2D B-spline
    (`project_on_plane_2d`) accurate to `< 1e-8` while keeping `bt::curve_on_plane` 0-ULP identical on OCCT's
    closed forms. On the 1,385-face `#3DBenchy` STEP file: read time 16.6 s → 1.89 s, volume 336,095 → 15,550.924
    (vs OCCT 15,550.953, 1.9e-6 relative), and `BRepCheck_Analyzer::is_valid_shape() == Ok(true)`.
