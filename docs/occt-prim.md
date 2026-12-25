# occt-prim: BRepPrim, BRepPrimAPI, BRepSweep (primitives and linear sweeps)

`crates/occt-prim` ports the primitive constructions of OCCT 8.0.2 (TKPrim): boxes and wedges, the solids of
revolution (cylinder, cone, sphere, torus, revolution of a curve) and the linear sweep (prism) of any shape. The
construction is OCCT's, step by step: the same sub-shapes created in the same order, the same sharing, orientations,
locations, tolerances, flags, 3D curves, pcurves (seams and degenerated pole edges included), surfaces and
parametrisations. Every result is compared with OCCT 8.0.2 through a full structural fingerprint: 1206 shapes,
707,133 numbers, all bit-identical (0 ulps).

## OCCT files and Rust modules

| OCCT 8.0.2 | Rust | Notes |
|---|---|---|
| BRepPrim_Builder | `builder.rs` (`PrimBuilder`) | with BRepTools::Update / UpdateFaceUVPoints for faces (private helper) |
| BRepPrim_GWedge, BRepPrim_Wedge, BRepPrim_Direction | `wedge.rs` (`Wedge`, `Direction`) | including the slot sharing quirks of degenerated wedges |
| BRepPrim_OneAxis, BRepPrim_Revolution, BRepPrim_Cylinder, BRepPrim_Cone, BRepPrim_Sphere, BRepPrim_Torus | `one_axis.rs` (`OneAxis`, `Kind`) | the virtual lateral-surface method is the `Kind` enum; the meridian is data |
| BRepPrimAPI_MakeBox, MakeWedge | `api.rs` (`MakeBox`, `MakeWedge`) | every constructor; Solid, Shell, the six faces |
| BRepPrimAPI_MakeOneAxis, MakeCylinder, MakeCone, MakeSphere, MakeTorus, MakeRevolution | `api.rs` (`MakeOneAxis`) | every constructor; Solid, Shell, Face (lateral) |
| Sweep_NumShape, Sweep_NumShapeIterator, Sweep_NumShapeTool | `sweep.rs` (`NumShape`, `NumShapeTool`) | |
| BRepSweep_Builder, BRepSweep_Iterator, BRepSweep_Tool | `sweep.rs` | thin wrappers, inlined |
| BRepSweep_NumLinearRegularSweep, BRepSweep_Trsf | `sweep.rs` (`Sweep<K: SweepKind>`, `SweepCore`) | the class hierarchy becomes a generic over the virtual methods |
| BRepSweep_Translation, BRepSweep_Prism, BRepPrimAPI_MakePrism | `prism.rs` (`Translation`, `Prism`, `MakePrism`) | Copy and Canonize, finite / infinite / semi-infinite; Generated, IsDeleted, First/LastShape |
| BRepSweep_Rotation, BRepSweep_Revol, BRepPrimAPI_MakeRevol | `revol.rs` (`Rotation`, `Revol`, `MakeRevol`) | partial, negative and full turns (angles past a turn reduced), Copy; CheckValidity, UpdateInnerTolerances, the copies of shared degenerated edges; Generated, IsDeleted, First/LastShape |
| BRepLProp::Continuity + BRepLProp_CLProps + BRepAdaptor_Curve (edges with a 3D curve) | `sweep.rs` (`continuity`, private) | what BRepSweep_Trsf::SetContinuity needs |
| GeomAdaptor_SurfaceOfLinearExtrusion::GetType / Plane / Cylinder | `prism.rs` (private) | the Canonize path of BRepSweep_Translation |
| BRepTools::IsReallyClosed | `sweep.rs` | |
| BRepLib::BuildCurves3d, CheckSameRange, SameRange | `sweep.rs` (`build_curves_3d`) | only the paths prisms of real shapes take (see Gaps) |

Used from other crates: occt-topo (shapes, BRep_Builder, BRep_Tool, its CurveOnPlane, the `.brep` reader in the
tests), occt-geom (curves, surfaces, GeomAdaptor_Curve / _Surface), occt-extrema (GeomProjLib::Curve2d for
MakeRevolution), occt-gprop (BRepTools::UVBounds for BRepSweep_Translation::DirectSolid), and for the rotational
sweep occt-brepadaptor (GeomAdaptor_SurfaceOfRevolution, BRepAdaptor_Curve / _Surface), occt-sewing
(BRepTools_Quilt), occt-extrema2 (Extrema_ExtCC for CheckValidity), occt-brepbuilder (UpdateInnerTolerances) and
occt-brepbuilder2 (BRepTools_ReShape).

## How it is tested

Oracles link OCCT 8.0.2 and print, for every case, the inputs and a fingerprint of the result
(`oracle/prim_fp.hxx`; Rust twin in `tests/common/mod.rs`):

- every TShape in pre-order, ids by first visit: type, the eight flags, children (id, orientation, location id),
  the vertex point/tolerance/point representations, the edge tolerance/flags and every curve representation
  (3D curve, curve on surface, curve on closed surface with both pcurves, continuity, UV end points, ranges),
  the face surface/location/tolerance/natural restriction;
- every location as its (datum, power) list and its 12 matrix values; every curve, pcurve and surface by handle
  (lines, conics, trimmed, B-spline and Bezier curves, 2D likewise; planes, cylinders, cones, spheres, tori,
  extrusions, revolutions, trimmed), shared handles reported once;
- explorer counts and map extents for vertices, edges, wires, faces, shells and solids.

So the comparison checks topology (structure, sharing, orientation, order), flags, locations and geometry, with
floats compared by ulps. A sample of the results is also written with `BRepTools::Write` and read back by OCCT and
by occt-topo's reader (`fpr`), which cross-checks the reader on primitive and swept shapes.

Prism inputs are built in OCCT with BRepBuilderAPI (polygons, faces with holes, tangent line/arc wires, B-spline
and Bezier edges, faces of every primitive kind, shells, compounds), written as `.brep` text and read back; OCCT
sweeps the read-back shape and the Rust test reads the same text, so both start from the same shape without
porting BRepBuilderAPI.

| Golden | Oracle | Cases | Shapes compared | OCCT errors reproduced | .brep read back | Numbers (all 0 ulps) |
|---|---|---|---|---|---|---|
| `prim_wedge.json` | `prim_wedge.cpp` | 320 | 303 | 17 | 44 | 297,632 |
| `prim_oneaxis.json` | `prim_oneaxis.cpp` | 530 | 479 | 51 | 54 | 171,805 |
| `prim_prism.json` | `prim_prism.cpp` | 460 | 424 | 36 | 85 | 237,696 |
| total | | 1,310 | 1,206 | 104 | 183 | 707,133 |

Cases: boxes (all four constructors, negative and zero sizes, 1e-7..1e300), wedges (ltx 0, = dx, negative; the
7-parameter form with point, edge and inverted tops); cylinders, cones (one radius 0 at either end, equal or
nearly equal radii, null height), spheres (full, cut at one or both poles, between latitudes, inverted latitudes,
negative angle), tori (minor = major, minor > major, partial meridians); angles 2π, 2π − 1e-13 (no sides),
2π − 1e-9, random; random frames; revolutions of segments (from the axis, parallel or normal to it), arcs (also
centred on the axis), full circles, B-splines, Beziers and ellipse arcs with all 8 constructors; prisms of
vertices, edges, wires, faces, shells, compounds and solids (error), located and reversed inputs, vectors below and
just above Precision::Confusion, Copy and Canonize on and off, infinite and semi-infinite directions.

The rotational sweep has its own golden, `prim_revol.json` (`oracle/prim_revol.cpp`, `tests/revol_golden.rs`):
33 BRepPrimAPI_MakeRevol cases (profiles off the axis and touching it, cones with a tip on the axis and two
sharing a pole, tori in both orientations, a sphere, a Bezier side, a face with a hole that a full turn splits into
two shells, skew and tilted axes, a located profile, an open wire, an edge, a vertex, Copy on and off, partial,
negative and full turns, and a profile crossing the axis). Each result's `.brep` is compared with OCCT's by
shapediff (all Identical), with IsDone, the counts, validity, FirstShape / LastShape and Generated / IsDeleted of
every profile edge and vertex. Volume and area match occt-gprop on OCCT's own shape read back to 1e-12; against
OCCT's numbers one case (the full turn of a Bezier side) is 4e-11 off, an occt-gprop difference on a surface of
revolution over a full period that OCCT's shape shows too.

Run: `make -C oracle bin/prim_wedge bin/prim_oneaxis bin/prim_prism` then the binaries (or `make -C oracle
goldens`), and `cargo test --release -p occt-prim`. `prim_fp.hxx` is not a Makefile dependency: after editing it,
rebuild with `make -B`.

## Agreement

All 1,206 shapes are identical to OCCT's: same TShape graph, flags, locations, representation lists and every
float bit for bit. The 104 OCCT errors are reproduced as `Err`.

Where release OCCT does not throw because the check is compiled out (`-DNo_Exception`) the port keeps the check
and the oracle records the case as an error (PORTING-GUIDE §4):

- `gp_Circ` with a negative radius: a torus whose meridian circle crosses the axis at VMin or VMax (minor > major)
  gets a parallel circle of negative radius in release OCCT. The port returns `Err(Construction)`; the oracle
  checks for negative circle radii and records the case as an error (4 cases).
- `BRepSweep_Prism` / `BRepSweep_Translation` with |V| ≤ Precision::Confusion: release OCCT goes on and builds
  NaN directions. The port returns `Err(Construction)`.

`BRep_Builder::UpdateVertex`'s explicit throw on infinite parameters (a box of size 1e300) is reproduced as
`Err(Domain)`.

## Benchmarks

`cargo run --release -p occt-prim --example bench` and `oracle/bin/prim_bench` (same workloads: 2000 constructions
per workload in a tilted frame, best of 5; OCCT 8.0.2 built `-O2`). ns per construction, two runs each, this
machine:

| Workload | OCCT 8.0.2 | Rust | Rust / OCCT |
|---|---|---|---|
| box (Solid) | 18,090 – 18,350 | 13,630 – 14,020 | 0.76 |
| wedge, 7 parameters | 17,810 – 18,820 | 14,170 – 14,340 | 0.78 |
| cylinder | 5,320 – 5,460 | 4,460 – 4,500 | 0.83 |
| cylinder, angle 3 | 13,730 – 13,870 | 11,270 – 11,340 | 0.82 |
| cone | 5,270 – 5,570 | 4,540 | 0.84 |
| sphere | 3,490 – 3,610 | 2,970 – 3,040 | 0.85 |
| sphere zone, angle 4 | 15,170 – 15,400 | 12,630 – 12,700 | 0.83 |
| torus | 3,020 – 3,060 | 2,660 – 2,670 | 0.88 |
| revolution of a B-spline (with projection) | 7,940 – 8,360 | 5,560 – 5,590 | 0.69 |
| prism of an 8-sided face | 41,400 – 41,520 | 36,230 – 36,460 | 0.88 |
| prism of a disk with a hole, Copy | 55,780 – 57,290 | 41,140 – 41,320 | 0.73 |
| prism of a slot wire (BRepLProp continuity) | 223,800 – 237,960 | 32,480 – 33,770 | 0.14 |

The slot-wire prism is dominated in OCCT by BRepLProp::Continuity on BRepAdaptor_Curve (adaptor construction and
CLProps per vertex/edge pair); the port evaluates the same derivatives on GeomAdaptor_Curve directly.

## Beyond OCCT: the ellipsoid (`src/ellipsoid.rs`)

OCCT has no ellipsoid primitive. Its way to make one is `BRepBuilderAPI_GTransform` of `BRepPrimAPI_MakeSphere` by
diag(a, b, c), and `MakeEllipsoid` does exactly that (`occt_projapprox::brep_convert::gtransform`). NurbsConvert gives
the sphere's exact rational B-spline (`Convert_SphereToBSplineSurface`), and an affine map of its poles, with the
weights kept, is the exact image. API: `MakeEllipsoid::new(a, b, c)` or `from_axes(ax2, a, b, c)`, then optionally
`.between_planes(z1, z2)` (planes across the c axis), `.with_latitudes(v1, v2)` (parametric latitudes) and
`.with_angle(angle)` (parametric angle about the c axis). Finish with `.solid()` / `.shape()`. The topology is
OCCT's GTransformed sphere: whole 1/3/2 F/E/V, halved 2/3/2, slab 3/3/2, wedge 3/5/2 (oracle
`a1-scratch/ell/ell.cpp`). `tests/ellipsoid.rs` checks volume, centroid and the inertia diagonal against the closed
forms (4πabc/3, V(b² + c²)/5, ...), and the area against Legendre's formula evaluated with Carlson's R_F and R_D,
all to 1e-10. On the same shape, OCCT's own `BRepGProp::SurfaceProperties` is off by 1.7e-7 (3.7e-3 without eps).
The surface is exact (implicit residual 1e-15), so the error is in OCCT's integration on rational patches.

## Not ported (gaps)

- **BRepPrimAPI_MakeRevol**: a profile crossing the axis gives `Err(Construction)` where OCCT leaves a null
  shape with IsDone false; Generated reads the sweep Shape() already built (OCCT may build a sub-shape's sweep on
  demand) and keeps BRepTools_History's Modified as a plain list (BRepTools_History is not ported).
- **BRepPrimAPI_MakeHalfSpace** (needs BRepExtrema / point classification to pick the side).
- **BRepPrim_FaceBuilder** (not used by any primitive).
- **Directing wires** (`Sweep_NumShape` of type WIRE in NumLinearRegularSweep): used by no OCCT sweep; `Err`.
- **BRepLib::BuildCurves3d** for edges without a 3D curve: only the degenerated-edge path (a no-op, after
  BRepLib::SameRange when the pcurves share one range) is ported. Edges that would get a 3D curve from GeomLib::To3d
  or GeomLib::BuildCurve3d, and pcurves that GeomLib::SameRange would reparametrize, give `Err(NotImplemented)`.
- **BRepLProp::Continuity** on edges without a 3D curve (BRepAdaptor_Curve on a curve on surface): `Err`.
- **History**: MakePrism's `Generated`, `IsDeleted`, `FirstShape`, `LastShape` are ported; the BRepBuilderAPI
  `Modified` / history-object plumbing is not.

## Follow-ups for other crates

- occt-gp: an unchecked `gp_Circ` / `Geom_Circle` constructor (what release OCCT builds with a negative radius),
  if bit-for-bit reproduction of release OCCT's degenerate tori is ever wanted.
- occt-topo: `brep::tool::curve_on_surface_index` returns `Some((None, None, ..))` past the last pcurve where its
  doc says `None`; callers must stop on a null surface (as `build_curves_3d` does).
- occt-topo: a public `BRepTools::Update(face)` / `UpdateFaceUVPoints` and `BRepTools::IsReallyClosed` (private
  here, in `builder.rs` and `sweep.rs`), and `BRepLib::CheckSameRange` / `SameRange`.
- occt-geom: `GeomAdaptor_SurfaceOfLinearExtrusion` / `GeomAdaptor_SurfaceOfRevolution` (the canonical recognition
  is private in `prism.rs`; the revolution one is needed for MakeRevol).
- A BRepAdaptor_Curve / BRepAdaptor_Surface and BRepLProp in a shared crate (occt-gprop has a face adaptor and
  `uv_bounds`, used here for DirectSolid).
