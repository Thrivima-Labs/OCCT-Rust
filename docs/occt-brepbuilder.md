# occt-brepbuilder: BRepLib_Make*, BRepBuilderAPI_Make*, BRepLib tolerance utilities, BRepTools helpers

`crates/occt-brepbuilder` ports OCCT 8.0.2's shape construction layer (TKTopAlgo BRepLib / BRepBuilderAPI):
vertices, edges on 3D curves and on pcurves + surfaces (every Init form, with vertex projection), polygons, wires
(including the merge of vertices within tolerance), faces (iso-line boundaries, surface + wire with CheckInside,
face + more wires), solids, rigid transforms, and BRepLib's UpdateTolerances / UpdateInnerTolerances /
CheckSameRange with BRepTools::Update / OuterWire / IsReallyClosed. Results are checked as whole shapes: the port's shape
is written with BRepTools::Write format 3 (`occt_shapediff::brep_write`, re-exported as
`occt_brepbuilder::brep_write`) and compared byte for byte with OCCT's text. Against OCCT 8.0.2: **25,200 ops;
15,120 result shapes byte-identical (24.2 MB of `.brep` text), 6,629 refusals with the same error enum value, 97
throws agreed, 0 disagreements** (plus 2 results where OCCT itself is nondeterministic, see below); 1,470 ops (5.8%)
not run because a piece below is not ported (listed under Gaps).

## Design notes

- Builders are values: `MakeEdge::curve_vertices_params(&c, &v1, &v2, p1, p2)` returns a `MakeEdge` holding
  `error()` (BRepLib_EdgeError), `is_done()`, `edge()` (Err(NotDone) when not done, as StdFail_NotDone) and
  `vertex1()` / `vertex2()`. One constructor per OCCT Init overload (`curve`, `curve_params`, `curve_points`,
  `curve_vertices`, `curve_vertices_params`, `curve_points_params`, `from_points`, `from_vertices`, and the same six
  with `pcurve_*` on a surface); the gp constructors of BRepLib_MakeEdge / _MakeFace are `MakeEdge::line/circle/…`
  and `make_face::plane/cylinder/…` returning the Geom handle to pass on.
- `Result` carries OCCT's exceptions (`Err`) apart from the builder's refusal (`Ok` with an error enum): a refused
  build is not an error.
- `BRepLib::Precision` is a process-wide atomic (`precision()` / `set_precision()`), as OCCT's static.
- BRepBuilderAPI_* are thin wrappers over BRepLib_* in OCCT and are not repeated: the BRepLib builders here are
  both.
- CheckInside uses occt-classify's `FClass2d` (BRepTopAdaptor_FClass2d); projection of vertices uses occt-extrema's
  Extrema_ExtPC, on `GeomAdaptorCurve` and on occt-brepadaptor's `CurveOnSurface` (a small `CurveTool` impl here).

## OCCT files and Rust modules

| OCCT 8.0.2 | Rust | Notes |
|---|---|---|
| BRepLib.cxx: Precision | `precision.rs` | |
| BRepLib_MakeVertex | `make_edge.rs` (`MakeVertex`) | |
| BRepLib_MakeEdge (3D and on surface), BRepBuilderAPI_MakeEdge | `make_edge.rs` (`MakeEdge`, `EdgeError`) | static Project (end points, then Extrema_ExtPC), trimmed curves unwrapped, ElCLib::AdjustPeriodic, closed and degenerated detection |
| BRepLib_MakePolygon, BRepBuilderAPI_MakePolygon | `make_polygon.rs` (`MakePolygon`) | |
| BRepLib_MakeWire (BRepLib_MakeWire.cxx), BRepBuilderAPI_MakeWire | `make_wire.rs` (`MakeWire`, `WireError`) | shared-vertex and proximity (copy edge, merged vertex) paths |
| BRepLib_MakeFace, BRepBuilderAPI_MakeFace | `make_face.rs` (`MakeFace`, `FaceError`, `is_degenerated`) | Init(S, bounds), Init(S, Bound), surface + wire, face (+ wire), Add, CheckInside |
| BRepLib_MakeSolid, BRepBuilderAPI_MakeSolid | `make_solid.rs` (`MakeSolid`) | shells, solid (+ shell), Add |
| BRepLib::CheckSameRange, UpdateTolerances (InternalUpdateTolerances, UpdShTol: mutable-input path), UpdateInnerTolerances | `brep_lib.rs` | |
| BRepTools::Compare(V, V), IsReallyClosed, OuterWire, UVBounds(F, W), Update, UpdateFaceUVPoints | `tools.rs` | |
| BRepBuilderAPI_Transform (Moved path) | `transform.rs` | |
| BRepTools::Write | re-export of `occt_shapediff::brep_write` | not ported twice |

Used from other crates: occt-topo (shapes, BRep_Builder, BRep_Tool, TopExp), occt-geom (curves, surfaces,
adaptors, iso curves), occt-gp (ElCLib, Precision), occt-extrema (Extrema_ExtPC), occt-brepadaptor
(Adaptor3d_CurveOnSurface, BRepAdaptor_Curve), occt-classify (BRepTopAdaptor_FClass2d), occt-bnd (BRepBndLib::Add,
BRepTools::UVBounds), occt-math (Epsilon), occt-shapediff (BRepTools::Write).

## How bit-identity is kept

- Same operation order as OCCT; the oracles are built with `-ffp-contract=off`; every oracle builds from shapes
  read back from the text the Rust side reads, so both start from the same bits.
- Results are compared as written text: geometry with 17 significant digits, tolerances, flags (Free, Modified,
  Checked, Closed, …), orientations, ranges, pcurves, shared sub-shapes and locations all have to match.
- Inputs passed as numbers are passed before normalisation (gp_Dir re-normalisation is not idempotent: the oracle
  normalises the very numbers the Rust side reads).

## Exceptions and the release build

The oracle is the release OCCT (`-DNo_Exception`): `Raise_if` checks are compiled out, real throws are kept.
Agreed throws (97): `GeomAdaptor_Curve::Load` ConstructionError and undefined values on offset curves during
projection (84 in the edge golden), `Geom_BSplineCurve` weights construction errors when a B-spline surface's iso
curve is built (8 in the face golden), `Geom2dAdaptor_Curve` construction in UpdateInnerTolerances (5). Edge and face
builders' refusals are enum values, not throws: 4,075 + 2,406 BRepLib_EdgeError (PointProjectionFailed,
ParameterOutOfRange, DifferentPointsOnClosedCurve, PointWithInfiniteParameter, DifferentsPointAndParameter,
LineThroughIdenticPoints all seen), 148 BRepLib_FaceError (ParametersOutOfRange); 2,607 wire Adds ending in
BRepLib_DisconnectedWire agreed one by one.

## Faithful quirks kept on purpose

- `MakeFace::face(F)` (BRepLib_MakeFace(F) / Init(F)) never calls Done(): until a wire is added the builder is not
  done (Face() throws StdFail_NotDone) though Error() is FaceDone.
- BRepLib_MakeWire: BRepLib_NonManifoldWire is never the Error() after an Add, since every connected Add ends with
  `myError = BRepLib_WireDone`; only DisconnectedWire survives.
- BRepLib_MakeEdge on a pcurve does not refuse a zero-length range (no LineThroughIdenticPoints check, unlike 3D);
  a reversed range on a non-periodic pcurve gives a REVERSED edge, on a 3D curve swapped vertices.
- MakePolygon's Add(gp_Pnt) uses Precision::Confusion for the vertex, not BRepLib::Precision; a point within either
  vertex's tolerance of the first vertex closes the polygon.
- UpdateTolerances forces vertex tolerances (they can go down: `TVertex::Tolerance(t)`), raises edge tolerances,
  sets face tolerances.

## OCCT undefined behaviour and nondeterminism excluded from the goldens

- All five oracles were built with `-fsanitize=address,undefined` and run in full: no report; brepb_edge,
  brepb_pcurve, brepb_wire, brepb_face outputs identical to the release goldens.
- brepb_util is not deterministic in OCCT itself: when a vertex TShape is used under two locations (prisms and
  revolutions of closed curves, 15 of 300 shapes), UpdateTolerances binds a tolerance for each (TShape, location)
  and sets them in the iteration order of an NCollection_DataMap hashed on TShape addresses, so the surviving
  value changes from run to run (three runs gave three different goldens; the ASan run differs from the release
  golden only in 2 such ops). The port sets them in first-bound order. The test accepts these results when the only
  differences are vertex tolerances (2 ops in the committed golden); the cases are flagged `multiloc` in the golden.
- BRepLib_MakeSolid(CompSolid) is not ported for the same reason (faces kept in a hash map keyed by address).
- Offset curves with offset 0 or a C0 basis do not read back in OCCT (null curve; inside a trimmed curve the
  reader crashes): the edge oracle does not generate them.

## Private helpers and follow-ups

- `tools::uv_bounds_wire` (BRepTools::UVBounds(F, W)) builds a face holding only the wire and calls occt-bnd's
  `uv_bounds`, because occt-bnd keeps AddUVBounds(F, E) private: expose it in occt-bnd and drop the detour.
- `tools::compare_vertices` (BRepTools::Compare) and the BRepTools functions here belong in occt-topo's brep_tools
  with BRepTools::Write (now in occt-shapediff).
- `make_edge.rs` has a `CurveTool` impl for `CurveOnSurface` (mapping errors to occt-extrema's): it belongs in
  occt-brepadaptor or occt-extrema.
- Port GCPnts_TangentialDeflection in occt-extrema: it would unblock 1,120 of the 1,470 ops not run here (see Gaps).

## Tests and agreement

`cargo test --release -p occt-brepbuilder` (goldens from `oracle/brepb_*.cpp`, case format in
`oracle/brepb_common.hxx`: an input compound written and read back by both sides, then ops each recording the error
enum value, the result written with BRepTools::Write, or a throw):

| Golden | What | Ops | Result shapes byte-identical | Refusals agreed | Throws agreed | Not run |
|---|---|---|---|---|---|---|
| brepb_edge | MakeEdge on 400 3D curves (lines, conics, Bezier, B-spline periodic or not, trimmed, offset) × every Init form: parameters in range / swapped / equal / ±1e-10 and far out / shifted by periods / infinite; points with noise 0–1e-2; vertices with tolerances 1e-7–1e-1, null, shared, coincident, far | 8,800 | 4,511 | 4,075 | 84 | 130 |
| brepb_pcurve | MakeEdge on pcurves (lines, circles, ellipses, Bezier, B-spline, trimmed) on 300 faces' surfaces (plane, cylinder, cone, sphere, torus, B-spline, extrusion, revolution), every Init form | 6,000 | 2,604 | 2,406 | 0 | 990 |
| brepb_wire | 200 polygons (points and vertices, repeats, closing on the first vertex, Close) and 400 wire cases (line and arc chains in any order and orientation, gaps under and over the tolerances: 1,069 vertex merges, closed chains, closed single edges, branches, disconnected edges, Add(wire)) | 3,600 | 2,718 | (2,607 DisconnectedWire Adds) | 0 | 0 |
| brepb_face | MakeFace(S, bounds, TolDegen) on 400 surfaces of 11 kinds (incl. cones through the apex, spheres to the poles, rectangular trimmed, offset), MakeFace(S, TolDegen), plane + wire with and without Inside (clockwise and counter-clockwise polygons, circles), face copies with holes | 4,100 | 3,569 | 148 | 8 | 275 |
| brepb_util | UpdateTolerances (both modes), UpdateInnerTolerances, BRepTools::Update (251 of 300 results differ from the input), CheckSameRange, OuterWire, IsReallyClosed, MakeSolid, Transform on 300 shapes (primitives, faces of every kind, faces with holes) with disturbed tolerances, moved vertices, shifted pcurve ranges | 2,700 | 1,718 + 2 order-dependent | 900 counts / indices | 5 | 75 |

## Benchmarks

`oracle/bin/brepb_bench` and `cargo run --release -p occt-brepbuilder --example bench`, same shapes
(`goldens/brepb_bench.brep`: 8 primitive solids, 8 faces with pcurve-only edges, 48 curve edges), best of 5 (best of
two runs each), equal checksums on all nine workloads:

| Workload | Rust ns/op | OCCT ns/op | OCCT / Rust |
|---|---|---|---|
| edge_par: MakeEdge(C, p1, p2) | 368.9 | 588.2 | 1.59 |
| edge_pnt: MakeEdge(C, P1, P2) with projection | 14,121.5 | 14,908.1 | 1.06 |
| edge_2d: MakeEdge(C2d, S, p1, p2) | 383.0 | 537.9 | 1.40 |
| polygon: 12 points, closed | 4,025.7 | 4,459.3 | 1.11 |
| wire: 12 edges added back to front | 2,708.0 | 2,014.0 | 0.74 |
| face_uv: MakeFace(S, bounds) | 2,088.5 | 2,949.0 | 1.41 |
| face_wire: plane + wire, Inside | 24,489.6 | 38,736.2 | 1.58 |
| utol: UpdateTolerances(solid, true) | 12,592.8 | 13,464.2 | 1.07 |
| uitol: UpdateInnerTolerances(solid) | 15,886.2 | 29,565.7 | 1.86 |

The wire workload is slower: each Add scans the wire's IndexedMapOfShape of vertices and occt-topo's map hashes
(TShape, Location) pairs with more work than OCCT's pointer hash.

## Not ported

- BRepLib_MakeFace(Wire, OnlyPlane) (BRepLib_FindSurface, then BRepLib::SameParameter), MakeFace on offset
  surfaces (ends with SameParameter): `Err(NotImplemented)`.
- BRepLib_MakeShell (needs BRepLib::BuildCurves3d and EncodeRegularity).
- BRepLib::SameParameter, SameRange (GeomLib::SameRange), BuildCurve(s)3d, EncodeRegularity, OrientClosedSolid,
  UpdateTolerances with a BRepTools_ReShape, BRepLib_FindSurface, BRepLib_MakeEdge2d, BRepLib_MakeWire::Add(list).
- BRepBuilderAPI_Transform through BRepTools_TrsfModification (copied geometry, scaled or negative transforms),
  BRepBuilderAPI_GTransform, BRepBuilderAPI_Copy, BRepBuilderAPI_Sewing (all on BRepTools_Modifier).
- BRepLib_MakeSolid(CompSolid) (see above).

## Gaps (ops not run, counted apart in the tests)

- 990 pcurve ops and 130 edge ops: Extrema_ExtPC on curves with a single C2 interval and a sampling length needing
  GCPnts_TangentialDeflection (Adaptor3d_CurveOnSurface of "other" type on non-planar surfaces; offset curves),
  which occt-extrema returns as NotImplemented.
- 275 face ops: MakeFace on offset surfaces (SameParameter).
- 75 util ops: scaled transforms (BRepTools_TrsfModification) and UpdateTolerances(…, true) on faces whose bounding
  box occt-bnd does not compute (free-form, swept, offset surfaces).
