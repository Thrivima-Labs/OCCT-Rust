# occt-check: shape validity (BRepCheck)

`crates/occt-check` ports OCCT 8.0.2's BRepCheck: the analyzer (BRepCheck_Analyzer, sequential mode), the result
base class, the status list with BRepCheck::Add and BRepCheck::Print, and the checks of vertices, edges (including
the SameParameter deviation through BRepLib_ValidateEdge), wires, faces, shells and solids. All 37 BRepCheck_Status
values exist; 24 of them appear in the goldens.

It was checked against OCCT 8.0.2 with five oracles on 1,483 shapes: every shape the occt-prim oracles build (wedges,
one-axis primitives, prisms), 67 results of OCCT's booleans, fillets, chamfers, sweeps and hollowing, and 74 shapes
built valid or broken on purpose with BRep_Builder. Each shape goes through a .brep text, so both sides analyse the
same bits.

| Measure | Result |
|---|---|
| Shapes analysed | 1,470 of 1,483 (13 refused as not ported, below) |
| Analyzer entries (sub-shape, orientation, location) | 50,548: map order, type, orientation and TShape identity equal |
| Status lists (own and per context) | 137,855, **0 mismatches**; IsValid on every entry equal |
| Values compared (Tolerance(), edge deviations) | **57,683, all bit-identical (0 ulps)** |
| OCCT throws | 61 Tolerance() exceptions, all agreed; the analyzer itself threw on no shape and recorded no CheckFail |
| Speed (analyzer with geometry) | Rust 0.68x OCCT's time |

The 13 refused shapes have a free-form pcurve whose sampling polygon turns back, where BRepCheck_Wire needs the
self-intersection of IntCurve_IntPolyPolyGen (not ported; `Error::NotImplemented`).

## Design notes

- **Results are an enum, not a class hierarchy.** `CheckResult` holds one of `VertexCheck`, `EdgeCheck`,
  `WireCheck`, `FaceCheck`, `ShellCheck`, `SolidCheck`; each embeds a `ResultBase` (the shape, the Minimum/Blind
  flags and the status map). OCCT's `BRepCheck_Result` virtuals (`InContext`, `Minimum`, `Blind`) become `match`es.
- **The analyzer's map.** OCCT keys its NCollection_IndexedDataMap with `IsEqual` (TShape, location and
  orientation). The port keeps the keys in insertion order with a hash index on (TShape address, orientation) whose
  buckets are compared with `is_equal`. Indices are 1-based as in OCCT. The status maps inside a result are keyed with
  `IsSame` and kept in insertion order: OCCT iterates them in hash order, but no status depends on that order, and
  the oracle sorts its output so the order does not matter in the comparison.
- **Two kinds of error.** `Error::Failure` is an OCCT exception (Standard_Failure and its subclasses): the analyzer
  catches it where OCCT catches it, and records `CheckFail`. `Error::NotImplemented` is a port gap or a place where
  OCCT has undefined behaviour: it aborts the analysis of the whole shape, so a refused shape never yields a partial
  answer that could look valid.
- **Parallel mode.** `BRepCheck_Analyzer(S, GeomControls, isParallel = true)` only changes scheduling; the port runs
  the sequential order, which is the one the goldens record.
- **Deviations are exposed.** `EdgeCheck::deviations` records each BRepLib_ValidateEdge run of InContext(face)
  (curve representation, kind, IsDone, distance) so the tests can compare the floating values that decide
  `InvalidCurveOnSurface`, not only the status.

## Ported files

| OCCT 8.0.2 | Rust | Notes |
|---|---|---|
| BRepCheck.cxx (Add, Print, PrecCurve, PrecSurface, SelfIntersection not used by the analyzer) | `status.rs`, `validate_edge.rs` | Print prints the 37 names |
| BRepCheck_Status.hxx, BRepCheck_ListOfStatus | `status.rs` | `Status` is `#[repr(i32)]` with OCCT's codes |
| BRepCheck_Result.cxx | `result.rs` | `StatusMap`, `ResultBase`, SetFailStatus |
| BRepCheck_Analyzer.cxx | `analyzer.rs` | Put, Perform (sequential), IsValid, ValidSub |
| BRepCheck_Vertex.cxx | `vertex.rs` | Minimum, InContext(edge/face), Tolerance |
| BRepCheck_Edge.cxx | `edge.rs` | Minimum, InContext(face/shell/solid), Tolerance, SetStatus, GeometricControls; CheckPolygonOnTriangulation returns NoError (no triangulations in occt-topo) |
| BRepLib_ValidateEdge.cxx | `validate_edge.rs` | the approximate method; the exact one is not ported |
| Extrema_GLocateExtPC / Extrema_GenLocateExtPC / Extrema_LocateExtPC | `locate_ext_pc.rs` | used by ValidateEdge's projection branch |
| BRepCheck_Wire.cxx | `wire.rs` | Minimum, InContext(face/shell), Closed, Closed2d, Orientation, SelfIntersect and their static helpers |
| BRepCheck_Face.cxx | `face.rs` | Minimum, InContext, IntersectWires, ClassifyWires, OrientationOfWires, SetUnorientable |
| BRepCheck_Shell.cxx | `shell.rs` | Minimum, InContext, Closed, Orientation (with Update), NbConnectedSet |
| BRepCheck_Solid.cxx | `solid.rs` | Minimum with its private BRepCheck_HSC (ToolSolid) |
| BRep_Tool::CurveOnSurface (checked) | `tool.rs` | see private helpers |

## How bit-identity is kept

- The same calls in the same order: ValidateEdge's sampling, the projection of the 3D curve on a plane
  (GeomProjLib::ProjectOnPlane, ProjLib_ProjectedCurve, Geom2dAdaptor::MakeCurve), Wire's 2D distances, Face's
  classification of wires through BRepTopAdaptor_FClass2d, Solid's classification of an inner point at parameter
  0.43213918 of the first non-degenerated edge, all through the ported lower crates (occt-gp ... occt-classify).
- `GetMaxDistance` multiplies by 1.00001 as OCCT does; the test compares the product.
- Edge::Tolerance keeps its order: the 3D adaptor with the edge's First and Last, then each pcurve; a closed
  surface's second pcurve uses only the representation's location. The 23 control points are evaluated in OCCT's
  loop order and the maximum is updated with the same comparisons.
- `IsEqual(double, double)` in OCCT means `|a - b| < RealSmall()` (f64::MIN_POSITIVE), not `==`; the port uses that
  where OCCT does (Wire's period checks).
- Release OCCT builds with `-DNo_Exception`: `Standard_*_Raise_if` checks are compiled out. Where OCCT builds a gp_Dir
  from a possibly null vector without the check, the port uses `dir_nc`/`dir2d_nc` (no zero check) so it follows the
  same arithmetic instead of returning an error.

## Exceptions and the release build

- Analyzer construction never throws in the goldens. Inside, Edge, Wire, Face and Shell exceptions are caught and
  become `CheckFail` (SetFailStatus on the shape and its context), exactly where OCCT's try blocks are.
- `BRepCheck_Edge::Tolerance()` throws for 61 edges (59 in the one-axis primitives, 2 in the broken shapes): the edge
  range is reversed, and the GeomAdaptor_Curve built on it throws (Standard_ConstructionError: it is an explicit
  `throw`, kept in release builds). The port returns `Error::Failure` from occt-geom for the same 61 edges.
- `Geom2dAdaptor_Curve::Load(null)` throws Standard_NullObject in OCCT; the port returns `Error::Failure` there.
- `Solid::Minimum` exceptions escape the analyzer constructor in OCCT (not caught); in the port they escape
  `Analyzer::new` as `Err(Error::Failure)`. None occurred in the goldens.

## Faithful quirks

- **Shell::Closed never reports RedundantFace.** It tests `if (!mapS.Add(aF))` on an NCollection_IndexedMap whose
  `Add` returns an index (never 0), so the condition is never true. The port reports what OCCT reports; the case
  RedundantFace appears in no golden; "solid with a face twice in its shell" gets InvalidImbricationOfShells and
  NotConnected in OCCT and in the port.
- **ValidSub's `break`.** For each sub-shape, IsValid looks for the context entry IsSame the shape; when a sub-shape
  has none, the `break` leaves the outer loop and IsValid returns true without looking at the remaining sub-shapes.
  The port keeps the same loop.
- **Explorer past its end.** `TopExp_Explorer::Current()` on an exhausted explorer returns the explored shape; Wire's
  orientation code relies on it and the port's explorer does the same.
- **DataMap::Bind overwrites.** Wire's vertex-to-edges map uses Bind, which replaces an existing value and returns
  false; the port does the same.
- **Shell::NbConnectedSet** walks its faces in the hash order of an NCollection_Map; the port walks them in insertion
  order. The count only decides NotConnected (more than one set), and it agrees on every shell of the goldens; a
  shell where OCCT's count depends on the address order would show here first.
- **Face::myMapImb, the box maps of IntersectWires** are hash-ordered in OCCT; the results do not depend on that order
  (each pair is tested), so the port iterates in insertion order.
- **Topology-only analysis is not cheaper per edge.** With GeomControls false OCCT still runs the topological parts of
  every check (wire closure, face classification), and so does the port; the benchmark's `analyzer_topo` row is only
  ~18% faster than the full one on both sides.

## OCCT undefined behaviour excluded from the goldens

The oracles ran under AddressSanitizer + UndefinedBehaviorSanitizer (oracle code instrumented, OCCT libraries not):
no report, and the outputs equal the -O2 builds byte for byte.

| Where | OCCT | Port |
|---|---|---|
| BRepCheck_Edge::InContext(face) when the edge's reference curve is a pcurve (no 3D curve) and no other pcurve is on the face | `occ::down_cast<GeomAdaptor_Curve>(myHCurve)` is null and is dereferenced: segfault (seen in the oracle: "box edge without its 3D curve") | `Error::NotImplemented`; the case is not in the golden |
| BRepCheck_Solid's ToolSolid when the EnclosedRegion loop breaks before init | uses an uninitialised classifier | `Error::NotImplemented` |
| BRepCheck_Wire::Orientation with a vertex index 0 in myMapVE | out-of-range access | `Error::NotImplemented` |

None of these was reached by a shape in the goldens except the first, which is excluded.

## Private helpers (follow-ups for other crates)

- `locate_ext_pc.rs`: Extrema_LocateExtPC (GLocateExtPC over a curve adaptor, GenLocateExtPC with math_FunctionRoot)
  belongs in **occt-extrema**.
- `validate_edge.rs`: BRepLib_ValidateEdge and BRepCheck::PrecCurve / PrecSurface belong in a BRepLib crate.
- `tool.rs::curve_on_surface`: occt-topo's `brep::tool::curve_on_surface` returns `None` when the computation of a
  pcurve on a plane fails, where OCCT throws; the checked version reruns `curve_on_plane` to surface the error. It
  belongs in **occt-topo** as a fallible variant.
- `wire.rs::auto_intersection_is_possible`: the first steps of IntCurve_IntPolyPolyGen's self-intersection
  (IntCurve_ThePolygon2d of twice NbSamples points, AutoIntersectionIsPossible). occt-int2d has the polygon but keeps
  it private; the full self-intersection belongs there (`GInter::perform_self(C, D, TolConf, Tol)`).
- `tool.rs::dir_nc`, `dir2d_nc`: unchecked gp_Dir constructors (release-build semantics); candidates for occt-gp.

## Tests and agreement

`cargo test --release -p occt-check` (5 tests; `-- --nocapture` prints the numbers). Each golden case is
`{name, brep, map, own, ctx, valid, tol, dev}` (format in `oracle/check_common.hxx`); the test reads the .brep with
occt-topo, runs `Analyzer::new(&shape, true)` and compares every entry.

| Golden (oracle) | Shapes | Refused | Entries | Status lists | Tolerances | Deviations | Bit-identical | Worst |
|---|---|---|---|---|---|---|---|---|
| check_prim_wedge (`check_prim_wedge.cpp`) | 324 | 0 | 16,902 | 49,060 | 12,472 | 7,488 | 19,960 / 19,960 | 0 ulps |
| check_prim_oneaxis | 523 | 1 | 8,727 | 20,786 | 5,901 | 3,035 | 8,936 / 8,936 | 0 ulps |
| check_prim_prism | 495 | 0 | 17,121 | 45,957 | 11,817 | 7,835 | 19,652 / 19,652 | 0 ulps |
| check_occt (booleans, fillets, ...) | 67 | 11 | 5,297 | 15,194 | 3,884 | 2,376 | 6,260 / 6,260 | 0 ulps |
| check_broken (BRep_Builder) | 74 | 1 | 2,501 | 6,858 | 1,849 | 1,026 | 2,875 / 2,875 | 0 ulps |
| **Total** | **1,483** | **13** | **50,548** | **137,855** | **35,923** | **21,760** | **57,683 / 57,683** | **0 ulps** |

The prim oracles include occt-prim's oracle files unchanged (`#define fp fp_hook`, `#define main prim_main`) and
analyse every distinct shape they fingerprint. 258 of the prim shapes are invalid in OCCT (degenerate parameters
the prim goldens test on purpose); the port agrees on all of them.

check_broken covers: vertices moved off their curves (inside and outside tolerance), SameParameter / SameRange /
Degenerated flags set wrongly, reversed and over-period ranges, shifted pcurve ranges, moved pcurves, a pcurve with
another parameterisation under SameParameter, missing pcurves on planes, cylinders and sphere poles, swapped seam
pcurves, an edge reversed in its wire, a bow-tie, wires missing an edge, disconnected, with a repeated edge, empty
wires, holes crossing or outside the outer wire, a hole oriented like the outer wire, nested holes, two outer wires,
the same wire twice, a face without surface, shells missing a face, with a reversed or repeated face, a fin, disjoint
faces, empty shells, solids with two outer shells, a cavity, a reversed shell outside, an internal shell, overlapping
shells, an empty solid, loose vertices and edges, an empty compound. The 24 statuses seen across the goldens: NoError,
InvalidPointOnCurve, NoCurveOnSurface, InvalidCurveOnSurface, InvalidCurveOnClosedSurface, InvalidSameRangeFlag,
InvalidSameParameterFlag, InvalidDegeneratedFlag, InvalidRange, EmptyWire, RedundantEdge, SelfIntersectingWire,
NoSurface, RedundantWire, IntersectingWires, InvalidImbricationOfWires, EmptyShell, InvalidImbricationOfShells,
UnorientableShape, NotClosed, NotConnected, SubshapeNotInShape, BadOrientationOfSubshape, EnclosedRegion. The 13 not
reached: InvalidPointOnCurveOnSurface, InvalidPointOnSurface, No3DCurve, Multiple3DCurve, Invalid3DCurve, FreeEdge,
InvalidMultiConnexity, InvalidWire, RedundantFace (see the quirk), BadOrientation, InvalidPolygonOnTriangulation,
InvalidToleranceValue, CheckFail.

Two builder constructions throw TopoDS_UnCompatibleShapes in OCCT (a face added directly to a solid) and are not
cases.

## Benchmarks

`oracle/bin/check_bench` (writes `goldens/check_bench.brep`, 37 shapes: primitives, booleans, fillets, chamfers, a
prism, a revolution, a hollowed box) and `cargo run --release -p occt-check --example bench`. Best of 5, two runs
each; checksums equal (703 and 8.000002818706291e-7).

| Workload | OCCT ns/op | Rust ns/op | Rust / OCCT |
|---|---|---|---|
| analyzer (per shape, geometric controls) | 555,000 - 575,000 | 381,000 - 386,000 | 0.68 |
| analyzer_topo (no geometric controls) | 442,000 - 477,000 | 321,000 - 336,000 | 0.71 |
| edge_tolerance (BRepCheck_Edge + Tolerance, per edge) | 1,535 - 1,620 | 1,335 - 1,430 | 0.88 |

OCCT pays for its handles, NCollection maps and virtual adaptors; the port's maps are vectors with a small index and
its adaptors are enums.

## Not ported

- **BRepAlgoAPI_Check**: it is BOPAlgo_ArgumentAnalyzer (self-interference through the Boolean operation's
  intersection, small edges, rebuilt faces, continuity); it needs the BOP stack and is not part of this crate.
- **Free-form self-intersection of a pcurve** (IntCurve_IntPolyPolyGen::Perform(C, D, ...)) when the polygon turns
  back: `Error::NotImplemented` (13 shapes of 1,483). The common case, a polygon that never turns back, is decided
  without it (see the private helper).
- **BRepLib_ValidateEdge's exact method** (GeomLib_CheckCurveOnSurface, `SetExactMethod(true)`):
  `Error::NotImplemented`. The analyzer uses it only when asked (`Analyzer::with_options(.., is_exact = true)`).
- **Parallel analysis** (OSD_Parallel): sequential only.
- **CheckPolygonOnTriangulation**: occt-topo carries no triangulations, so it returns NoError.
- **The occt-classify gaps** surface here: a face whose wires FClass2d cannot classify without its thin-wire
  refinement, or a solid whose inner point needs the polyhedral IntCurveSurface, would return NotImplemented; none
  was reached in the goldens.

## Gaps and follow-ups

1. Port IntCurve_IntPolyPolyGen's self-intersection in occt-int2d and expose it; then remove the NotImplemented in
   `wire.rs` and rerun the 13 refused shapes.
2. Move the private helpers above to their crates (LocateExtPC to occt-extrema, ValidateEdge to a BRepLib crate,
   checked CurveOnSurface to occt-topo, unchecked directions to occt-gp).
3. Exercise the statuses never reached (list above). CheckFail needs an exception inside a check, which none of the
   builder shapes produced; FreeEdge and InvalidMultiConnexity are set by Edge::InContext(shell/solid), which the
   analyzer's Perform never calls in OCCT 8.0.2's sequential order, so they are reachable only by calling the
   results directly.
4. ValidateEdge's exact method once GeomLib_CheckCurveOnSurface is ported.
5. Add shapes from OCCT's `data/occ` .brep files, as occt-classify's oracles do.
