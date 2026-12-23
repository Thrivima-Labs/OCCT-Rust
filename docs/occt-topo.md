# occt-topo: TopAbs, TopLoc, TopoDS, TopExp, TopTools, BRep data, BRepTools text reader

`crates/occt-topo` ports the topology layer of OCCT 8.0.2 (TKBRep): the shape graph, locations, exploration,
shape maps, the BRep geometry attached to vertices, edges and faces, BRep_Builder, BRep_Tool, and the reader of
the `.brep` text format. Every result is checked against OCCT 8.0.2 itself (oracle programs in `oracle/topo*.cpp`,
goldens in `goldens/topo*.json`); every float agrees bit for bit.

## Design: `Arc` handles, not an arena

A shape is `Option<Arc<TShape>> + Location + Orientation`, like `TopoDS_Shape` (handle + location + orientation).

- `TShape` holds its flags in an `AtomicU16` (type in bits 0-3; Free, Modified, Checked, Orientable, Closed,
  Infinite, Convex, Locked as in TopoDS_TShape), its children in `RwLock<Arc<Vec<Shape>>>`, and for vertices,
  edges and faces the BRep data (`TVertex`, `TEdge`, `TFace`) behind an `RwLock`.
- A `TopoDS_Iterator` takes a snapshot of the children (one read lock, one reference count) and walks it without
  locking. `Builder::add`/`remove` copy the vector only while a snapshot is alive (`Arc::make_mut`).
- Identity is the `Arc` pointer: `is_partner` (same TShape), `is_same` (+ same location), `is_equal`
  (+ same orientation), OCCT's definitions. Maps hash the pointer and the location.
- `Location` is OCCT's immutable list of (datum, power) items with shared tails. The head is the rightmost factor.
  Each node caches its cumulative `Trsf` (OCCT's TopLoc_SListOfItemLocation caches the same), so
  `transformation()` costs nothing, and equality is by datum pointer and power.

Why not an arena (a `Vec` of nodes with integer ids, as truck and some Rust B-rep kernels do):

1. **Faithfulness.** OCCT's semantics hang on handle identity: IsSame/IsPartner, maps keyed by TShape, sharing a
   sub-shape between parents, `EmptyCopy`, Free/Locked flags guarding mutation, copies that share or don't share
   TShapes. With `Arc`, each of these is the same operation on the same kind of object, so explorer order, map
   indices and every flag come out identical (tested below). An arena would need a global store or per-shape
   stores, and every "same TShape" question would turn into store-plus-id bookkeeping that OCCT doesn't have.
2. **Sharing across shapes.** A box and a compound holding 400 located copies of it share TShapes. With `Arc`
   that is free. With an arena it needs one store shared by all shapes, or copying.
3. **OCCT 8 itself keeps both.** OCCT 8.0.2 adds `BRepGraph`/`BRepGraphInc` to TKBRep: an incidence-table graph
   with integer node ids, built *from* handle-based TopoDS shapes for algorithms that want flat, cache-friendly
   traversal. The port follows the same split. TopoDS is ported faithfully on `Arc`, and an arena/graph layer
   can come later on top of it, as in OCCT 8, without changing the semantics everything else depends on.
4. **Cost.** The benchmarks below show the `Arc` design within ±0.4x of OCCT. The extra cost is atomic reference
   counts and uncontended read locks, about what OCCT's own `Standard_Transient` atomics cost.

The cost of the choice: TShape data behind `RwLock` (thread-safe sharing without `unsafe`) costs about two atomics
per child-list snapshot. Deep explorations (edges and vertices of a shell) are about 1.3x slower than OCCT
because of this. There is no `unsafe` in the crate.

## OCCT files to Rust modules

| OCCT (TKBRep) | Rust |
|---|---|
| TopAbs (ShapeEnum, Orientation, State, Compose/Reverse/Complement, Print) | `top_abs` |
| TopLoc_Datum3D, TopLoc_Location, TopLoc_ItemLocation, TopLoc_SListOfItemLocation | `top_loc` (`Datum3D`, `Location`) |
| TopoDS_TShape and subclasses, TopoDS_Shape, TopoDS_{Vertex..Compound}, TopoDS (casts) | `topods` (`TShape`, `Shape`, typed newtypes, `topods::edge()` ...) |
| TopoDS_Builder (Make*, Add, Remove), TopoDS_Iterator | `topods::Builder`, `topods::Iterator` |
| TopExp_Explorer, TopExp (MapShapes, MapShapesAndAncestors, MapShapesAndUniqueAncestors, FirstVertex, LastVertex, Vertices, CommonVertex) | `top_exp` |
| TopTools_IndexedMapOfShape, TopTools_IndexedDataMapOfShapeListOfShape, TopTools_MapOfShape (NCollection_* keyed by TopTools_ShapeMapHasher) | `top_tools` |
| BRep_TVertex, BRep_TEdge, BRep_TFace, BRep_CurveRepresentation family (GCurve, Curve3D, CurveOnSurface, CurveOnClosedSurface, CurveOn2Surfaces), BRep_PointRepresentation family | `brep` (enums `CurveRepresentation`, `PointRepresentation`) |
| BRep_Builder | `brep::builder` (methods on `topods::Builder`) |
| BRep_Tool | `brep::tool` |
| BRepTools::Read, BRepTools_ShapeSet, TopTools_ShapeSet, TopTools_LocationSet, GeomTools::GetReal, GeomTools_{Curve,Curve2d,Surface}Set (reading) | `brep_tools::read` |

OCCT exceptions become `Result` under the same conditions: `Error::{FrozenShape, UnCompatibleShapes, LockedShape,
Domain, TypeMismatch, NullObject, NoSuchObject, Construction, Format}`. Like OCCT, `TopoDS_Builder::Remove` on a
non-Free shape fails only in a checked build; the port always returns `Err(FrozenShape)`.

## OCCT quirks kept (on purpose)

- `Builder::add` marks the component not Free *before* checking compatibility, as OCCT does. The flags differ per
  kind: compounds and solids are not Orientable, and vertices are Closed and Convex from construction.
- Map indices are insertion order, as in OCCT. `TopTools_MapOfShape` iteration order depends on pointers in OCCT
  and is insertion order here.
- BRep_Builder: `UpdateEdge` with a 3D curve keeps the range of the last GCurve it inspected.
  `UpdateEdge(pcurve)` removes all representations on (S, L); the closed variant removes the first only, and its
  UV-points overload sets the UV points of the second pcurve only. `Degenerated` uses `E.Location()` without
  predividing. `Transfert` sends a seam through the single-pcurve branch. `UpdateVertex(V, Par, E, S, L)` looks up
  with L not predivided. `MakeFace` sets the tolerance without raising it. `BRep_TFace::EmptyCopy` does not copy
  NaturalRestriction. `BRep_Tool::Range(E, S, L)` sets Modified.
- The text reader parses like a C++ istream: an integer stops at the first non-digit, `GetReal` is `Strtod` on a
  word, and shape references count from the end of the full TShape table.

## Not in OCCT

- `topods::changes` counts the changes in place, all shapes together, and `Shape::changed_since` tells whether a shape or
  anything in it was changed since then, whichever shape it was changed through. While it was not, a result made from the
  shape is still valid; `occt-bop` uses it for that.

## Not ported

- `BRep_Tool::CurveOnPlane` is ported (see "Follow-ups" below) except where OCCT approximates: the projection of
  an offset curve, or of a conic seen at an angle with KeepParametrization (ProjLib_ProjectOnPlane::PerformApprox).
  There `curve_on_plane` returns `Err(NotImplemented)` and `curve_on_surface` returns `None` with `stored = false`.
- Polygons and triangulations (BRep_Polygon3D, BRep_PolygonOnTriangulation, Poly_*), and the matching sections of
  the `.brep` format. The reader refuses a file that has any.
- `BRepTools::Write` (only reading is ported) and V1 files' `Check` pass (BRepTools::Update on faces).
- TopoDS_HShape, DumpJson, the Locked check on Make* out-parameters, BRepLib.

## Tests and agreement

| Test | Golden (oracle) | What is compared | Result |
|---|---|---|---|
| `tests/loc.rs` | `topo_loc.json` (`topo_loc.cpp`) | 3000 random TopLoc operations (Multiplied, Divided, Predivided, Powered -4..4, Inverted) over 7 datums: item lists, IsIdentity, equality against a pool, the cumulative `gp_Trsf` | all 3000 equal; 67 equal pairs; 42000 trsf values bit-identical |
| `tests/build.rs` | `topo_build.json` (`topo_build.cpp`) | 60 random scripts of TopoDS_Builder Make/Add/Remove, orientation and location ops (Moved/Located, checked and unchecked), EmptyCopied and flag setters: result codes, flags, children, iterator (4 cumOri/cumLoc combos), explorer for every type with a random avoid, IsPartner/IsSame/IsEqual | 3516 operations, 2032 iterator values, 2563 explorer values and 3600 relations, all equal |
| `tests/shapes.rs` | `topo_shapes.json` (`topo_shapes.cpp`) | 10 real shapes (BRepPrimAPI box, cylinder, sphere, cone, torus, prism; located/reversed/shared compound; nested compound; hand-built face with INTERNAL edge and EXTERNAL vertex; compsolid), written as `.brep` text and read back by both sides: location table and trsf, TShape table, iterator, explorer for all 36 find/avoid pairs, MapShapes per type and all 4 full-map combos, 10 ancestor maps, 6 unique-ancestor maps, TopExp vertex queries, CommonVertex, and BRep_Tool: points, tolerances, SameParameter/SameRange/Degenerated/IsGeometric/HasContinuity/MaxContinuity, ranges, 3D curve and pcurve presence and ranges, IsClosed(E,F), UVPoints, Parameter(V,E), Parameter(V,E,F), Parameters(V,F), Continuity(E,F1,F2), IsClosed(S), MaxTolerance | 49210 values; 48910 numbers, all bit-identical (0 ulps); none skipped (the 160 values that depended on CurveOnPlane, 16 edge-face pairs each in the prism and the compsolid, are now compared) |
| `tests/curve_on_plane.rs` | `extrema_curveonplane.json` (`extrema_curveonplane.cpp`) | 1780 edges without pcurves (every curve kind, edge and surface locations, sometimes scaled) on planes and rectangular trimmed planes: BRep_Tool::CurveOnSurface's null flag, range, 2D curve kind and bounds, Value + D1 at 7 parameters | 34646 values bit-identical; 87 OCCT exceptions agreed; 674 cases skipped where OCCT approximates (PerformApprox) |
| `tests/brep_read_geom.rs` | `extrema_brepread.json` (`extrema_brepread.cpp`) | 120 `.brep` texts with 2D parabola/Bezier/B-spline (rational, periodic)/offset/trimmed pcurves on planes, cylinders, spheres, rectangular trimmed and offset surfaces: surface kind and values, pcurve kind, range, D1, IsClosed(E,F), UVPoints | 19816 values bit-identical |

Run: `cargo test -p occt-topo -- --nocapture` (prints the counts). Regenerate the goldens with
`make -C oracle bin/topo_loc bin/topo_build bin/topo_shapes` and `oracle/bin/<name> > goldens/<name>.json`.
The oracles keep every shape alive until they exit, so TShape addresses are never reused and first-seen ids are
stable. The Rust tests do the same.

## Benchmarks

`cargo run --release -p occt-topo --example bench` and `oracle/bin/topo_bench`, same workloads and sizes (a 60x60
grid shell built with BRep_Builder: 3721 vertices, 7320 edges, 3600 wires and faces; a compound of 400 copies of a
10x10 grid under 3 nested locations). Each number is the best of 5 runs, then the minimum over 5 alternating
process runs. The machine was shared with other builds, so expect ±15%.

| Workload | OCCT 8.0.2 (ns) | Rust (ns) | Rust/OCCT |
|---|---|---|---|
| build (per sub-shape created) | 98.0 | 142.3 | 1.45 |
| explore faces (per face) | 9.5 | 6.6 | 0.69 |
| explore edges (per occurrence) | 18.2 | 23.8 | 1.31 |
| explore vertices (per occurrence) | 21.8 | 29.6 | 1.36 |
| MapShapes(EDGE) (per occurrence) | 53.7 | 41.9 | 0.78 |
| MapShapesAndAncestors(EDGE, FACE) (per occurrence) | 105.7 | 87.9 | 0.83 |
| IndexedMap FindIndex (IsSame hashing) | 3.4 | 2.2 | 0.65 |
| explore 40000 faces under 3 nested locations | 14.7 | 9.2 | 0.63 |

Maps, lookups and located exploration are faster: open addressing with no per-node allocation, and locations that
cache their cumulative transformation. Deep exploration and building are slower. Each child-list snapshot takes a
read lock, and each TShape costs an extra allocation for its child vector. Ways to close the gap: inline storage
of small child lists, and a lock-free snapshot (`arc-swap`-like) for the children.

## Gaps and next steps

- CurveOnPlane's approximation branches wait on ProjLib's approximations in occt-extrema.
- BRepTools::Write, polygons and triangulations, and BRepLib (SameParameter, BuildCurves3d) are not ported yet.
- No scripted golden test of BRep_Builder's update operations on their own. They are exercised through the reader
  (MakeVertex, MakeEdge, UpdateEdge with 3D curves, pcurves and seams with UV points, Range, SameParameter,
  SameRange, Degenerated, Continuity, MakeFace, UpdateFace, NaturalRestriction, vertex point representations)
  and through the BRep_Tool goldens above.

## Follow-ups (from the occt-extrema work)

- **occt-extrema dependency.** occt-topo now depends on occt-extrema (which depends on occt-geom, never on
  occt-topo).
- **`brep::tool::curve_on_plane(e, s, l)`** ports BRep_Tool::CurveOnPlane. It accepts a plane or a rectangular
  trimmed plane, the edge's 3D curve moved by `Curve location .Predivided(L)` with TransformedParameter, then
  isValidTrimRange, Geom_TrimmedCurve(C3D, f, l, true, false), `geom_proj_lib::project_on_plane(.., normal,
  keep = true)`, `ProjectedCurve` on GeomAdaptor_Surface(GP), `make_curve`, and the basis of a trimmed result. It
  returns `Result<(Option<HCurve2d>, First, Last), occt_extrema::Error>`; `Err` marks the approximation branches.
  `curve_on_surface` / `curve_on_surface_sl` keep their tuple signature and fall back to it, as OCCT does
  (`stored = false`).
- **`is_plane`** now also accepts rectangular trimmed and offset surfaces whose basis is a plane (IsPlane).
  **`uv_points`** projects the vertices on a rectangular trimmed plane too (GRTS / GP).
- **Reader:** `brep_tools::read` builds 2D parabolas (4), Bezier (6), B-spline (7) and offset (9) curves
  (Geom2d_OffsetCurve(BC, p), isNotCheckC0 false), and rectangular trimmed (10, both senses true) and offset
  (11, isNotCheckC0 true) surfaces, as GeomTools_Curve2dSet / GeomTools_SurfaceSet do.
- **Tests:** `topo_shapes` now asserts that nothing is left to CurveOnPlane (gap count 0). `curve_on_plane.rs` and
  `brep_read_geom.rs` use the occt-extrema test helpers through `#[path]`.
