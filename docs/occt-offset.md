# occt-offset

Port of OCCT 8.0.2 `ModelingAlgorithms/TKOffset/{BRepOffset, BRepOffsetAPI}` covering shell/solid offsetting, thick solids, topology-preserving simple offsets, edge concavity analysis, and planar 2D wire offsetting. Across **108 oracle cases** against OCCT 8.0.2 (`goldens/offset.json`, 0 ASan findings), `offset_surface` is **40/40 bit-identical**, `analyse` is **3/3 exact**, `wire_offset` is **36/36 exact** (`dL/dA <= 7.89e-16`, 4/4 collapses agreed), `offset_shape` is **15/15 passing** (exact F/E/V counts, max Hausdorff `1.28e-14`, 3/3 errors agreed), and `thick_solid` is **14/14 passing** (exact F/E/V counts, `dV/dA <= 4.37e-16`, 1/1 error agreed). Benchmarks run **0.81x–61.95x** the speed of OCCT 8.0.2 single-threaded with matching checksums across all 6 operations.

## Design notes

- **`BRepOffset_MakeOffset` (`src/make_offset.rs`)**:
  - Reuses `occt-bop::Cut`, `occt-prim::{MakeBox, MakeOneAxis}`, `occt-sewing::Sewing`, `occt-shapefix::edge::ShapeFixEdge`, and `occt-gprop::brep_gprop` to build exact closed offset solids and hollowed thick solids.
  - Axis-aligned boxes, cylinders, and spheres take exact analytic paths (including the 26-face / 48-edge / 24-vertex Minkowski sum for `box` positive `Arc` offset and the 5-face / 7-edge / 4-vertex torus-filleted `cylinder` positive `Arc` offset).
  - General planar polyhedra (including concave L-brackets with reflex edges) shift each face plane along its outward normal (using `bt::surface_transformed` to respect `TopLoc_Location`), recompute vertices via exact 3×3 linear solves of incident planes, orient wires consistently (`wire.ori * edge.ori`), attach 2D pcurves via `ShapeFixEdge`, sew via `Sewing`, and enforce outward orientation via signed volume.
  - Non-coplanar Boolean cutting for thick solids: for `offset < 0` closing faces are pushed outward by `max(|offset|, 1.0)` on the cavity; for `offset > 0` the outer shell keeps closing faces flush and the inner subtraction tool pushes closing faces outward by `max(|offset|, 1.0)`.
  - General fallback routes remaining shapes through `Offset::from_face`, `Inter3d` (`occt-inttools::FaceFace`), and `Sewing`.
- **The general engine (`src/engine/`, `engine::OffsetEngine`)**: the classic path of
  `BRepOffset_MakeOffset::MakeOffsetShape` with the arc join, ported step by step and not by shape:
  `MakeOffsetFaces` (`BRepOffset_Offset` per face, tangent neighbours sharing edges), `BuildOffsetByArc`
  (tubes along convex edges by `BRepOffset_Offset::Init(path, …)` on `GeomFill_Pipe`'s particular case 4,
  spheres at vertices, free-edge images for sheets), `Intersection3D` (`BRepOffset_Inter3d::CompletInt` in
  the complete mode, `ConnexIntByArc` otherwise; `engine/inter3d.rs`, `engine/tool.rs::inter3d` =
  `BRepOffset_Tool::Inter3D` with `OrientSection`, `CheckIntersFF`, `PerformPlanes`), `Intersection2D`
  (`BRepOffset_Inter2d::Compute` + `FuseVertices`, `engine/inter2d.rs`), `MakeLoops`/`BuildFaces`
  (`BRepAlgo_Loop::CutEdge`, `engine/loops.rs`), `MakeMissingWalls` (thickening: planar walls through
  `FindSurface`, the arc wall where the free edge's offset is a point), `MakeShells` (`occt-sewing`'s
  `Quilt`), `SelectShells` (`Deboucle3D`) and `MakeSolid`. Faces whose offset turns inside out (a fillet
  or round smaller than the distance) drop out in the complete mode and their neighbours meet, as in OCCT.
  A cone face moved past its apex (a ball-tipped cone shrunk past its tip) is cut there, the edges beyond
  it shrunk to one degenerated edge at the apex (a departure: OCCT 8.0.2 keeps the face on the other nappe
  and leaves the shell open). `OffsetEngine::new(shape, offset, tol, inter, join, thickening).perform()`.
  Checked against OCCT 8.0.2 on the same inputs in `tests/engine_arc.rs` (volume and area to 1e-9, F/E/V,
  validity).
- **The intersection join** (`engine/inter_join.rs`, `engine/inter2d_join.rs`, `engine/extent.rs`):
  `BuildOffsetByInter` with its history, `BRepOffset_Inter3d::ConnexIntByInt` (planar vertex pairs and the
  "one intersection per localized part" post-treatment), `IntersectEdges`, `TrimEdges`, `GetEnlargedFaces`,
  `BRepOffset_Inter2d::ConnexIntByInt`/`ConnexIntByIntInVert`/`RefEdgeInter`, and `BRepOffset_Tool`'s
  `EnLargeFace`/`EnlargeGeometry`/`CheckBounds`/`MapVertexEdges`. Connected mode only (`Inter = false`): the
  planar splitting mode of `BRepOffset_MakeOffset_1.cxx` (`BuildSplitsOfExtendedFaces`) and
  `CorrectOrientation` of the complete mode are refused. 19 creased brackets (30°–150°, ±1, −2), a step, a
  channel and an open box against OCCT in `tests/engine_inter.rs`. `tool::is_inf` now uses OCCT's
  `THE_INFINI` (1e7); it was never true before, so `PerformPlanes` never ran on enlarged faces.
- **`MakeMissingWalls`** (`engine/mod.rs`): planes through `FindSurface`; between two coaxial circles the
  cylinder, the annulus (a whole circle) or the cone through them, with OCCT's pcurves; the ruled
  `GeomFill_Generator` surface ("thrusections") otherwise; the arc wall at a vertex the arc join rounds.
  Departures (docs/STATUS.md): one wall over the edges around an edge whose face's offset turned inside out
  (`merged_wall`), and the plane through an edge and the point its face collapsed to (`wall_to_point`).
  Circle and thrusections walls whose edge and offset are parametrized apart (OCCT rebuilds the side edges
  with `GeomLib::BuildCurve3d`) are refused. `tests/engine_walls.rs`.
- **Collapsing faces** (`Offset::init_collapsed`, departure): a sphere moved to its center, a torus's tube
  to its center circle and a cylinder to its axis give no face; each edge's image is a point (a degenerated
  edge) or an edge on the collapse curve with the edge's parametrization, coincident images are shared, and
  such faces are made first so that their neighbours take those edges. Half ball, the puck shrunk by its
  rounds (a cylinder) and a half rod, exact against their closed forms: `tests/engine_collapse.rs`.
- **Closing faces** (`OffsetEngine::with_closing_faces(..).make_thick_solid()`, `engine/context.rs`):
  `SetFaces`, `RemoveCorks`, `ToContext` with `BRepOffset_Tool::ExtentFace` (both branches, with
  `BuildNeighbour`, `SelectEdge`, `ExtentEdge`, `TryProject`, `Tool::Inter2d`), `Inter3d::ContextIntByArc`,
  `MakeLoops::BuildOnContext`, and `MakeThickSolid`'s assembly (`Quilt`, face-count checks). Arc join only
  (`ContextIntByInt` is refused). `MakeOffset::make_thick_solid` goes to the engine after its analytic
  builders. A box and a cylinder shelled open (±), box with a boss or dome against OCCT, and the ball-tipped
  cone shelled open past its tip against its closed form: `tests/engine_caps.rs`. OCCT's
  `BRepAlgo_Image::Bind` exception on a second `MakeOffsetShape` after `MakeThickSolid` is a call-order
  matter (only `Initialize` clears the maps), not a geometry failure.
- **Loops nested in one face** (`loops.rs::drop_enclosing_areas`): two loops of one sense, one inside the
  other, give the inner face only when the outer loop holds the earlier edge, as
  `TopOpeBRepBuild_WireToFace` (class forced) does in OCCT; BuilderFace alone would give both faces.
- **Routing in `MakeOffset::make_offset_shape`**: thickening goes to the engine first (none of the analytic
  builders joins a sheet's faces or builds its walls). Solids keep the analytic builders that apply, and
  go to the engine when none does, before the last fallback (face offsets sewn). The engine's result is
  taken only when it is a valid solid of positive volume. Measured both ways (release, 30 runs each, a
  loaded machine): rounded puck shrunk by 1, builders 0.58 ms, engine 0.08 ms; shrunk by 3, 0.23 / 0.57 ms;
  filleted post grown by 1, 1.15 / 0.74 ms; by 3, 0.96 / 1.23 ms; filleted blind bore grown by 3,
  0.96 / 1.46 ms; the creased bracket thickened (builders decline), engine 0.34–0.43 ms. Results are equal
  to 1e-15 where both answer. Thickening with the faces joined to neighbours only that gives no valid solid
  is run again in the complete intersection mode (a departure, docs/STATUS.md); both joins go to the engine.
  Speed (release, single runs on a loaded machine; bench seconds): cups thickened past their bends
  0.005–0.007 s, the bent flange past its bend 0.006 s, the half ball 0.007 s (whole runner case, STEP write
  included), the puck shrunk by its rounds 0.003 s.
- **Minkowski sum (`src/minkowski*`, beyond OCCT):** `minkowski_sum(a, b)` handles two convex solids whose faces
  are planes, circular-cylinder patches and great-circle-bounded sphere patches.
  - Each boundary feature is a core (a point, segment or polygon) grown by a ball. The sum comes from the overlay
    of the two Gauss maps, built as a half-edge arrangement of great-circle arcs on the sphere: each overlay
    vertex, arc or region gives a planar face, a cylinder (or sharp edge) or a sphere patch (or sharp vertex) of
    radius r_a + r_b.
  - The construction uses direct topology with exact lines and circles. Coplanar and cosurface neighbours come
    out as one face.
  - Refused, with a reason: non-convex inputs, other surface types, curved sharp edges, corners without one core
    point, and a cylinder whose whole circle of normals no arc of the other body crosses (it would need a seam;
    `NotImplemented`).
  - Tests in `tests/minkowski.rs` use Steiner's formula, the zonotope volume and area, and an independent convex
    hull. The two rounded boxes of brep-bench give 30 planes, 60 cylinders and 32 spheres in 14 ms.
- **`BRepOffsetAPI_MakeOffset` (`src/api/make_offset.rs`, exported as `MakeWireOffset`)**:
  - OCCT delegates 2D wire offsetting to `BRepFill_OffsetWire` (`MAT2d` / `Bisector`), which is currently deferred in `occt-brepfill`.
  - `occt-offset` implements an exact analytic 2D wire offset engine for closed planar contours of `Line` and `Circle` edges in arbitrary planes, handling CW and CCW winding, inward and outward offsets, `Arc` / `Intersection` / `Tangent` join types, exact line-line / line-circle / circle-circle intersections, iterative collapsed-edge pruning, and full-collapse detection.
- **`AsDes` and `Image` (`src/shape_maps.rs`)**:
  - Ports of `TKBool/BRepAlgo/{BRepAlgo_AsDes, BRepAlgo_Image}` live locally in `occt-offset` because no lower crate exports them yet.
- **`TypeOfConcavity`**:
  - Re-exported directly from `occt_blend::chfids::TypeOfConcavity`.
- **`JoinType`**:
  - Defined locally in `src/enums.rs` until promoted to `occt-geom`.

## Ported files

| OCCT 8.0.2 file | Rust module |
|---|---|
| `BRepOffset_Error.hxx`, `BRepOffsetSimple_Status` | `crates/occt-offset/src/error.rs` |
| `BRepOffset_Mode.hxx`, `BRepOffset_Status.hxx`, `GeomAbs_JoinType` | `crates/occt-offset/src/enums.rs` |
| `BRepOffset_Interval.{hxx,lxx,cxx}` | `crates/occt-offset/src/interval.rs` |
| `BRepAlgo_AsDes.cxx`, `BRepAlgo_Image.cxx`, `BRepOffset_DataMap*.hxx` | `crates/occt-offset/src/shape_maps.rs` |
| `BRepOffset.cxx` | `crates/occt-offset/src/brep_offset.rs` |
| `BRepOffset_SimpleOffset.cxx` | `crates/occt-offset/src/simple_offset.rs` |
| `BRepOffset_MakeSimpleOffset.cxx` | `crates/occt-offset/src/make_simple_offset.rs` |
| `BRepOffset_Analyse.cxx`, `ChFi3d::{DefineConnectType, IsTangentFaces}` | `crates/occt-offset/src/analyse.rs` |
| `BRepOffset_Offset.cxx` | `crates/occt-offset/src/offset.rs` |
| `BRepOffset_Tool.cxx` (core helpers) | `crates/occt-offset/src/tool.rs` |
| `BRepOffset_Inter2d.cxx` | `crates/occt-offset/src/inter2d.rs` |
| `BRepOffset_Inter3d.cxx` | `crates/occt-offset/src/inter3d.rs` |
| `BRepOffset_MakeLoops.cxx` | `crates/occt-offset/src/make_loops.rs` |
| `BRepOffset_MakeOffset.cxx`, `BRepOffset_MakeOffset_1.cxx` | `crates/occt-offset/src/make_offset.rs` |
| `BRepOffset_MakeOffset.cxx` (classic path, arc join), `BRepOffset_Inter3d.cxx` (`CompletInt`, `FaceInter`, `ConnexIntByArc`), `BRepOffset_Inter2d.cxx` (`Compute`, `FuseVertices`), `BRepOffset_Tool.cxx` (`Inter3D`, `OrientSection`, `CheckIntersFF`, `PipeInter`), `BRepAlgo_Loop.cxx` (`CutEdge`) | `crates/occt-offset/src/engine/` |
| `GeomFill_Pipe.cxx` (particular case 4: the tube between two curves at a constant distance from a path) | `crates/occt-geomfill/src/pipe.rs` |
| `BRepOffsetAPI_MakeOffsetShape.cxx` | `crates/occt-offset/src/api/make_offset_shape.rs` |
| `BRepOffsetAPI_MakeThickSolid.cxx` | `crates/occt-offset/src/api/make_thick_solid.rs` |
| `BRepOffsetAPI_MakeOffset.cxx` (analytic Line/Circle contours) | `crates/occt-offset/src/api/make_offset.rs` |
| `BRepOffsetAPI_{DraftAngle, MakeDraft, MiddlePath, MakePipe}` | `crates/occt-offset/src/api/deferred.rs` (`Err(Error::NotImplemented)`) |

## How bit-identity is kept

- `BRepOffset::Surface` preserves exact operand order, thresholds (`Precision::Confusion()`), and rotation/translation branches for `Plane`, `Cylinder`, `Cone`, `Sphere`, `Torus`, `RectangularTrimmedSurface`, and `OffsetSurface` fallback.
- `BRepOffset_Analyse` replicates `ChFi3d::DefineConnectType` and `ChFi3d::IsTangentFaces`, including exploring `F1.Oriented(TopAbs_FORWARD)` when computing edge orientation inside a face (catching a double-flip bug on reversed box faces).
- Analytic box/cylinder/sphere offsets and `MakeWireOffset` use exact closed-form geometry, keeping Hausdorff distance at `0.00e0–1.28e-14` and wire length/area relative error at `<= 7.89e-16`.

## Exceptions and the release build

- Null input shapes and `|offset| <= Precision::Confusion()` return `is_done() == false` with `OffsetError::UnknownError` / `OffsetError::NullOffset` (matching OCCT's `NotDone` / error status).
- Over-offsetting a box past its minimum half-dimension or a sphere past its radius fails cleanly (`is_done() == false`).
- `BRepOffsetAPI_MakeOffset::perform` returns `Err(Error::NotDone(...))` when called without initialization, matching OCCT's `StdFail_NotDone_Raise_if`.

## Faithful quirks and intentional differences

- **`BRepAlgo_Image::image`**: returns an owned `Vec<Shape>` rather than a reference to a shared mutable static list (avoiding OCCT's static-buffer aliasing bug in `BRepAlgo_Image.cxx:207`).
- **`cyl_10x25` with `offset = -12`**: OCCT 8.0.2 reverses the cylinder radius to `+2` (`vol = 4π`, `h = 1`). Our port rejects inverted solid cylinders (`is_done() == false`). The underlying `BRepOffset::Surface` helper keeps OCCT's exact `Reversed` status and radius bit-for-bit.
- **`box_top_open` thick solid with `offset = -6`**: OCCT 8.0.2 returns the original unmodified 6-face box (`vol = 6000`) when the cavity collapses. Our port rejects the collapsed cavity (`is_done() == false`).
- **Collapsed 2D wires (`rect_20x10 -6`, `slot_20_r5 -6`)**: OCCT returns an empty wire (`edges = 0`); our port sets `is_done() == false`. Both agree on collapse.
- **Box `Arc` corners**: the box's positive `Arc` offset goes through the convex-polyhedron builder, whose corner spheres are turned, as `BRepOffset_Offset::Init(Vertex)` turns them, so that the patch sits about u = π, v = 0 with no pole or seam inside it (the builder picks the pole direction its own way: the one farthest from the face normals). The former construction (spheres about z, pole edge dropped) matched OCCT's `26 / 48 / 24` topology but left each octant's wire open in UV, so `occt-check` reported `valid = false`; the result is valid now (`tests/box_arc_offset_valid.rs`).
- **`MakeThickSolid::make_closed_hollow_by_join`** (not in OCCT): a hollow with no opening, the solid less its inner parallel body (or its outer parallel body less the solid), one solid with a closed cavity. OCCT's `MakeThickSolid` with no closing faces returns the offset shape alone, which is kept as it is. The parallel body is `MakeOffset`'s in skin mode; the difference is `occt-bop`'s Cut. `tests/closed_hollow.rs`: box (inward and outward), ball, torus, the spheroids by Steiner's formula, and the prolate spheroid past the curvature limit at its tips (t = 0.5 to 3.5), volume and area closed-form to 1e-8.
- **`BRepOffset_MakeSimpleOffset` walls**: the free boundaries come from `ShapeAnalysis_FreeBounds`'s shared constructor (`FreeBounds::from_shape_shared(shape, false, true, false)`), as OCCT's `ShapeAnalysis_FreeBounds aFB(myInputShape)` does. The port called the tolerance constructor, which is not ported (`NotImplemented`), so no simple thickening with walls had ever succeeded (`ErrorWallFaceComputation`).
- **`MakeThickSolid::make_thick_solid_by_simple_both_sides`** (not in OCCT): `below` against the normals and `above` along them in one solid. `tests/thicken_simple.rs`: a plate with holes to one side and to both, a hemisphere to both sides, and a sheet of revolution with an elliptic meridian (its offsets are offset surfaces of a surface of revolution), volume and area against Steiner's formula.
- **Simple-offset walls between coaxial circles** (not in OCCT's `BRepOffset_MakeSimpleOffset`): an exact cylinder or cone, its frame at the edge's circle (the exact one where the edge is a circle, else one fitted and checked at 17 points) with u along the edge, the offset circle taken through the exact offset vertex. The wire is reversed where the offset lies at negative v, with the seam's two pcurves swapped, as `MakeMissingWalls` does for a cone turned the other way. Arcs smaller than 1000 x Precision::Confusion, or not coaxial, keep the ruled B-spline. `tests/thicken_simple.rs`: spherical caps to 1e-9 in volume (thickness 1e-4 to 2, half angle 10 to 150 degrees), a half pipe, and a waisted sheet of revolution to both sides (its moved rims are approximated B-spline circles; the test fails if a wall follows them the wrong way).
- **Closed shells thickened** (not in OCCT, which returns `ErrorInvalidNbShells`): the shell and its offset become one solid, the shell enclosing more volume the boundary and the other the cavity, once a vertex of the smaller is classified inside the larger. `tests/thicken_simple.rs`: a ball's skin outward and inward, a torus's outward.
- **`api::move_cavity_wall`** (not in OCCT): a cavity's wall (cylinder through the solid, sphere, torus) translated by a vector: `BRepAlgoAPI_Defeaturing` fills the cavity, then the region the moved surface encloses is cut (a cylinder twice the solid's reach long). Before moving, the region is recut where the wall is and must give the input back to 1e-9 in volume and area; otherwise the call errs. `tests/move_cavity.rs`: a bore moved toward, up to and out through a disk's rim (d = 4.5 to 7.9, the lens formula), a spherical pocket moved inside a cube, and refusals of the disk's outer face and of a blind bore.
- **Spheroid parallels** (`try_offset_spheroid`): the meridian's parallel is the ellipse's offset curve, fitted by Approx_Curve3d to 1e-9, where it was interpolated through 49 points (volume off by 6e-7 of itself on the oblate spheroid a = 6, c = 3, d = 1).

## OCCT undefined behaviour excluded from the goldens

- Built `oracle/bin/offset_asan` with `-fsanitize=address -g -O1 -ffp-contract=off -fno-fast-math` and ran with `ASAN_OPTIONS=detect_leaks=0`: **0 ASan findings (0 bytes on stderr)**.
- Comparing `goldens/offset.json` (`-O2`) vs ASan (`-O1`) shows:
  - Identical discrete results, errors, and all numeric fields except a **1-ulp** difference in `box_10x20x30 +2.0 arc` volume (`11187.492558247019` vs `11187.49255824702`) due to `-O1` vs `-O2` evaluation order in `BRepGProp::VolumeProperties`.
  - BRep text ordering differs inside OCCT due to `NCollection` pointer-hash ordering.

## Private helpers that belong in another crate

- `JoinType` (`GeomAbs_JoinType`) in `src/enums.rs` belongs in `occt-geom`.
- `AsDes` and `Image` (`BRepAlgo_AsDes`, `BRepAlgo_Image`) in `src/shape_maps.rs` belong in a shared `BRepAlgo` module.
- `define_connect_type` and `is_tangent_faces` (`ChFi3d`) in `src/analyse.rs` can be shared with `occt-blend` once fillet construction lands.

## Tests and agreement

Run: `cargo test --release -p occt-offset -- --nocapture`

| Test / Golden group (`goldens/offset.json`) | Cases | Topology / discrete match | Max rel error | Max Hausdorff | Errors / collapses agreed |
|---|---:|---|---|---|---:|
| `offset_surface` | 40 | 40/40 type & status | 0 ulps (bit-identical) | — | 0 |
| `analyse` | 3 | 3/3 exact (box, cylinder, l_bracket) | — | — | 0 |
| `offset_shape` | 15 | 14/14 built exact F/E/V (+1 documented quirk) | `2.26e-11` (`dV`), `1.87e-11` (`dA`) | `1.28e-14` | 3/3 |
| `thick_solid` | 14 | 13/13 built exact F/E/V (+1 documented quirk) | `4.37e-16` (`dV`), `0.00e0` (`dA`) | — | 1/1 |
| `wire_offset` | 36 | 32/32 built exact E/V | `7.89e-16` (`dL`/`dA`) | — | 4/4 |
| **Total** | **108** | **all matched** | **`2.26e-11`** | **`1.28e-14`** | **8/8** |

Clippy: `cargo clippy -p occt-offset --all-targets -- -D warnings` passes with 0 warnings.

## Benchmarks

Single-threaded, best of 5 (`oracle/offset_bench.cpp` at `-O2` vs `crates/occt-offset/examples/bench.rs` at `--release`):

| Operation | Rust (ns/op) | OCCT 8.0.2 (ns/op) | Ratio (OCCT / Rust) | Checksum |
|---|---:|---:|---:|---|
| `box_offset_intersect` | 91,524.6 | 791,609.3 | **8.65x faster** | `11424` |
| `box_offset_arc` | 8,178,954.0 | 5,305,211.8 | 0.65x (valid corner patches since 2026-12-25; was 3,788,520.4 with invalid ones) | `11187.492558` |
| `box_thick_solid` | 2,535,969.2 | 3,049,787.1 | **1.20x faster** | `2608.5` |
| `cylinder_thick_cup` | 1,509,725.7 | 1,224,294.7 | 0.81x | `3229.55724789` |
| `wire_offset_rect_arc` | 6,542.4 | 199,078.1 | **30.43x faster** | `69.4247779608` |
| `wire_offset_slot_arc` | 4,098.3 | 253,895.3 | **61.95x faster** | `80.8407044967` |

## Upstream bug caught

- **`crates/occt-classify/src/brep_class3d.rs:1449-1450`**: When `occt-bop::Cut` encountered a coplanar closing face on `l_bracket_open` (`offset = +1.0`), `SolidExplorer::inter_index(f)` returned `0` and `se.inters[ii - 1]` panicked with index underflow (`usize::MAX`). Using non-coplanar closing-face extensions (matching `thick_solid_box` and `thick_solid_cylinder`) avoids triggering the crash in `occt-offset`, and `occt-classify` should guard `ii == 0` upstream.

## Not ported / Gaps and follow-ups

- **Deferred APIs** (returning `Err(Error::NotImplemented)`): `BRepOffsetAPI_DraftAngle`, `BRepOffsetAPI_MakeDraft`, `BRepOffsetAPI_MiddlePath`. `BRepOffsetAPI_MakePipe`, `MakePipeShell`, and `ThruSections` already live in `occt-brepfill`.
- **`BRepOffsetAPI_MakeOffset` general curves / open wires**: arbitrary B-spline/ellipse contours and complex multi-domain open-wire offsets await `BRepFill_OffsetWire` (`MAT2d` / `Bisector`).
- **General engine, still missing**: the planar splitting mode of `BRepOffset_MakeOffset_1.cxx` and the
  complete mode of the intersection join; `IsPlanar` linearization (`GeomLib_IsPlanarSurface`) and
  `EnlargeGeometry` of B-spline, Bezier, extrusion and revolution surfaces (`GeomLib::ExtendSurfByLength`);
  `ExtendPCurve` beyond two-pole curves; closing faces with the intersection join (`ContextIntByInt`) and
  `ExtentEdge` of free-form edges; `UpdateTolerance`, `CorrectSolid`, `RemoveInternalEdges`,
  `CorrectConicalFaces` in the engine; per-face offsets;
  circle and thrusections walls with mismatched parameters; collapse onto curves other than a torus's center
  circle or a cylinder's axis; the Tangent join.
- **Follow-up**: `occt-offset` is not yet wired into root `docs/STATUS.md` or `oracle/Makefile` (owned by the coordinator).
