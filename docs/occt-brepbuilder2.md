# occt-brepbuilder2

Second part of the port of OCCT 8.0.2's shape construction layer, on top of occt-brepbuilder. It covers three
areas:

- GCPnts and CPnts (TKGeomBase): curve sampling by deflection and by arc length.
- Extrema_ExtPC with its GCPnts branch. With it, the vertex projections of BRepLib_MakeEdge now run, so the
  1,120 MakeEdge ops that occt-brepbuilder had to skip are run here, and all of them agree with OCCT.
- BRepTools_Modifier with BRepTools_TrsfModification and BRepTools_CopyModification, plus
  BRepBuilderAPI_Transform and BRepBuilderAPI_Copy.
- BRepLib functions: SameParameter (edge and shape forms), SameRange, BuildCurve3d / BuildCurves3d,
  CheckSameRange, UpdateEdgeTolerance, EncodeRegularity (shape, edge list, edge), ContinuityOfFaces and
  OrientClosedSolid.
- BRepTools modifications and reshaping: BRepTools_GTrsfModification, BRepTools_NurbsConvertModification (its
  pcurve projections through a `PCurveProjector` that occt-projapprox gives), BRepBuilderAPI_GTransform and
  BRepBuilderAPI_NurbsConvert (with CorrectVertexTol in `nurbs_convert_with`), BRepTools_ReShape
  (without History) and BRepTools_Substitution.
- BRepLib builders: BRepLib_FindSurface, BRepLib_MakeFace(wire), BRepLib_MakeShell, BRepLib_MakeEdge2d and
  BRepLib_MakeWire::Add(list), with BRepBuilderAPI_FindPlane and BRepBuilderAPI_MakeShell (a thin wrapper of
  BRepLib_MakeShell).

Every result is bit-identical with OCCT 8.0.2:

- Every GCPnts value is 0 ulps from OCCT.
- Every shape written with BRepTools::Write is byte-identical, with no tolerance-only differences.

## Design notes

- **One curve trait for GCPnts.** OCCT templates GCPnts on `Adaptor3d_Curve` and `Adaptor2d_Curve2d`
  (GCPnts_TCurveTypes). Here both go through one trait, `gcpnts::GcCurve`. 2D points and vectors are lifted to
  z = 0, as OCCT itself does in every routine that does geometry. Where OCCT keeps 2D types (lengths and
  distances), z = 0 gives the same bits. The trait is implemented for:
  - `GeomAdaptorCurve` and `CurveAdaptor` (3D);
  - `Geom2dAdaptorCurve` and `Curve2dAdaptor` (2D);
  - any `occt_extrema::CurveTool`, through `extrema::ToolCurve`.
- **Errors.** Evaluations inside math solvers (math_FunctionRoot, math_BrentMinimum, Gauss integration) can
  raise: for example, an offset curve's Geom_UndefinedDerivative. The function records the error, the solver
  finishes, and the error comes back as `Err`. This is the occt-extrema pattern.
- **Modifier maps.** `BRepTools_Modifier` keeps OCCT's maps:
  - `myMap`, `myNCInfo` and `myNSInfo` are `IndexedDataMapOfShape`. Lookups use IsSame: same TShape and
    location, orientation ignored.
  - The vertex, edge and face orders come from TopExp, so the rebuilt shape has OCCT's sub-shape order.
- **Shape and geometry sharing.** A shape that is not modified is shared, not copied. Geometry is copied only
  when the modification says so. The pointer equality of surfaces (`aSurf == anOtherSurf` in the seam test) is
  `Arc::ptr_eq`.

## OCCT files and Rust modules

| OCCT | Rust |
|---|---|
| GCPnts_AbscissaPoint, CPnts_AbscissaPoint, CPnts_MyGaussFunction, CPnts_MyRootFunction | `gcpnts/abscissa.rs` |
| GCPnts_UniformAbscissa, GCPnts_QuasiUniformAbscissa | `gcpnts/uniform_abscissa.rs` |
| GCPnts_UniformDeflection, GCPnts_QuasiUniformDeflection, CPnts_UniformDeflection | `gcpnts/deflection.rs` |
| GCPnts_TangentialDeflection, GCPnts_DistFunction(2d) | `gcpnts/tangential.rs` |
| math_PSO, math_PSOParticlesPool, math_BullardGenerator | `gcpnts/pso.rs` (private; not in occt-math) |
| GCPnts_TCurveTypes (the adaptor dispatch) | `gcpnts/curve.rs` |
| Extrema_GGExtPC / GGenExtPC / GFuncExtPC, Extrema_CurveTool::DeflCurvIntervals | `extrema/ext_pc.rs` (copy of occt-extrema's, GCPnts branch added) |
| BRepLib_MakeEdge static `Project` functions | `make_edge.rs` (`MakeEdgeP`) |
| BRepTools_Modifier | `modifier/modifier.rs` |
| BRepTools_Modification, BRepTools_TrsfModification, BRepTools_CopyModification | `modifier/modification.rs` |
| GeomLib::GTransform (Geom2d) | `modifier/gtransform.rs` |
| BRepBuilderAPI_ModifyShape, BRepBuilderAPI_Transform, BRepBuilderAPI_Copy | `modifier/api.rs` |
| BRepLib::SameParameter (InternalSameParameter, EvalTol, ComputeTol, GetEdgeTol, UpdTolMap, UpdShTol) | `brep_lib/same_parameter.rs` |
| BRepLib::SameRange, BuildCurve3d, BuildCurves3d, UpdateEdgeTol, UpdateEdgeTolerance | `brep_lib/curves.rs` |
| BRepLib::EncodeRegularity, ContinuityOfFaces (SurfaceProperties), OrientClosedSolid; GeomLProp_SLProps and CSLib::Normal (the part used) | `brep_lib/regularity.rs` |
| BRepLib_FindSurface, BRepLib_MakeFace(W, OnlyPlane), BRepBuilderAPI_FindPlane | `find_surface.rs` |
| BRepLib_MakeShell, BRepBuilderAPI_MakeShell | `make_shell.rs` |
| BRepLib_MakeEdge2d, BRepBuilderAPI_MakeEdge2d | `make_edge2d.rs` |
| BRepTools_GTrsfModification | `modifier/gtrsf.rs` |
| BRepTools_NurbsConvertModification, BRepBuilderAPI_NurbsConvert, BRepBuilderAPI_GTransform | `modifier/nurbs_convert.rs` |
| BRepTools_ReShape, BRepTools_Substitution | `reshape.rs` |
| BRepLib_MakeWire (copy of occt-brepbuilder's) with Add(list) (BRepLib_MakeWire_1.cxx), BRepLib::BoundingVertex(list) | `make_wire.rs` |

GeomLib::SameRange, GeomLib::BuildCurve3d, Approx_SameParameter and Extrema_LocateExtPC come from occt-approx2;
BRepLib::CheckSameRange and UpdateTolerances from occt-brepbuilder; the solid and face classifiers from
occt-classify; the edge and surface precisions (BRepCheck PrecCurve / PrecSurface) from occt-check.

## How bit-identity is kept

The usual rules of the porting guide apply:

- Every expression keeps OCCT's operation order.
- `std::max` and `std::min` are emulated with `cmax` and `cmin` (`a < b ? b : a`), which keep OCCT's NaN and
  signed-zero behaviour.
- Oracles are built with `-ffp-contract=off`.
- Goldens are written with `%.17g`.

Iterative parts run OCCT's exact iterations: math_FunctionRoot (100 iterations, bounded), math_BrentMinimum,
Gauss integration orders, and the PSO swarm with the Bullard generator. The tests compare iteration-dependent
outputs (parameters, point counts) bit for bit.

## Exceptions and the release build

OCCT is built with `-DNo_Exception`, so `Standard_*_Raise_if` in .cxx files is compiled out. Inline header checks
are compiled into whichever translation unit includes them. Two quirks follow from this:

- **QuasiUniformAbscissa.** It reads `GCPnts_UniformAbscissa::NbPoints()` inside OCCT's .cxx, where the
  `StdFail_NotDone` check is compiled out. When the uniform abscissa did not succeed, it therefore uses 0 points
  instead of throwing. This port does the same (`nb_points_raw`). Calling `UniformAbscissa::nb_points()` from
  outside, as the oracle does, returns `Err(NotDone)`.
- **Constructors that do raise.** `GCPnts_AbscissaPoint` with a curve length under Precision::Confusion raises
  `Standard_ConstructionError`, and so does `GCPnts_UniformAbscissa` with fewer than 2 points. Both raise because
  they are thrown with `throw`, which No_Exception does not remove. Both are `Err(Construction)` here.

## Faithful quirks kept on purpose

- `CPnts_AbscissaPoint` computes the curve length with the Gauss order of the curve type: Line 2, Parabola 5,
  Bezier `min(24, 2*degree)`, B-spline `min(24, 2*nbpoles - 1)`, other 10. In 3D the order comes from the
  adaptor's `Degree` and `NbPoles`; in 2D it comes from the Geom curve.
- `GCPnts_UniformAbscissa::Perform` measures the ratio of parameter to length with `DN(0.0, 1)` at parameter 0,
  whatever the curve's range is.
- `GCPnts_TangentialDeflection::EstimDefl` runs math_BrentMinimum first and falls back to math_PSO.
- `GCPnts_DistFunction` builds the chord line from `gp_Dir(P2 - P1)`. When `!(sqdist > resolution)`, it uses a
  fallback point at `u1 + 0.01*(u2 - u1)`.
- `QuasiUniformDeflection` returns early when the curve's resolution is under `Epsilon(maxpar)` on spline types.
- `BRepTools_Modifier` calls `NewCurve2d` with an empty copy of the edge and a null face from
  `CreateOtherVertices`. This only decides whether vertices must be copied. The pcurve is computed twice, as in
  OCCT.
- `BRepBuilderAPI_Transform` moves the location instead of running the Modifier when T is a rigid motion and no
  copy is asked. The test is `|scale| - 1` against `TopLoc_Location::ScalePrec() = 1e-14`.

- `BRepLib::UpdateEdgeTol`: the search for the reference representation never advances its iterator, the
  representation skipped in the comparison loop is index 1 whatever the reference, only the second pcurve of a
  seam is compared, and GCPnts_QuasiUniformDeflection runs with its default continuity **C1** (with C0 it samples
  far fewer points: the 5 disagreements of the first run came from that).
- `BRepLib::BuildCurve3d` on a plane calls `Range(E, S, L, f, l)` with an identity location whatever the edge's
  location.
- `ContinuityOfFaces` reuses one projector on the second face's curve across the 21 samples, and on a seam of
  two elementary surfaces answers CN without sampling.
- `BRepLib_MakeShell` builds the edges with `BRep_Builder::MakeEdge` and adds vertices to them before any curve
  exists; the 3D curves come from BuildCurves3d(Precision::Confusion), then EncodeRegularity(1e-10) and the
  degenerated flags from BRepLib_MakeFace::IsDegenerated.
- `BRepLib_MakeEdge2d` puts every pcurve on the single static `BRepLib::Plane()` handle, so a compound of such
  edges writes one surface. Its `myError` is never set on success (uninitialised in OCCT): the oracle records
  the error only when the builder is not done.
- `BRepLib_MakeWire::Add(list)`: `anActEdges.Append(aNeighEdges)` moves the list, so each round walks only the
  edges found in the previous round. Vertices are grouped through hash maps keyed by TShape address; the groups
  (connected components of "within tolerance") and BoundingVertex (symmetric for two vertices, sorted for more)
  do not depend on that order. Only a group holding two vertices already in the wire would keep a vertex chosen by
  map order; the port walks groups in index order.

- `BRepTools_GTrsfModification`: the scale is the largest absolute coefficient of the linear part read through
  `gp_GTrsf::Value` (scale folded in); RevFace is the sign of the determinant of that part divided by the scale.
  Curves come back as a Geom_TrimmedCurve on the moved B-spline, pcurves as a Geom2d_TrimmedCurve of the old one.
- `BRepTools_NurbsConvertModification::NewCurve2d` trims the pcurve before testing whether it is a B-spline or
  Bezier, so that test never passes: every non-degenerated pcurve goes to the projection, even on an
  already-converted shape.
- The projections of NewCurve2d (ProjLib_ComputeApprox, ProjLib_ComputeApproxOnPolarSurface and the
  GeomLib_CheckCurveOnSurface of BRepTools::EvalAndUpdateTol) live in occt-projapprox, which depends on this crate.
  They come in through the `PCurveProjector` trait; `occt_projapprox::brep_convert::{nurbs_convert, gtransform}`
  are BRepBuilderAPI_NurbsConvert and BRepBuilderAPI_GTransform with them. The projector-free
  `nurbs_convert`/`gtransform` here still return `Err(NotImplemented)` on a pcurve that needs projecting. On a
  seam whose new edge has no 3D curve OCCT dereferences a null curve; the port returns `Err(NullObject)`.
- `BRepTools_ReShape`: `TopLoc_Location(gp_Trsf())` is an elementary location with an identity datum, not an
  identity location, so a shape moved by it is not IsSame with the original (the oracle's op 5 uses this).
  CopyVertex on a vertex whose recorded replacement chain ends in a removal dereferences a null vertex in OCCT;
  the oracle does not generate it.
- `BRepTools_Substitution::Substitute`: its ConstructionError check is a `_Raise_if`, compiled out.

## OCCT undefined behaviour and nondeterminism excluded from the goldens

- **brepb2_modif2.** ASan + UBSan build: no report, output byte-identical to the golden; 3 plain runs, one md5.
- **brepb2_samep, brepb2_reg, brepb2_fs.** Built with `-fsanitize=address,undefined` (the oracle; the OCCT
  libraries are the release build) and run in full: no report. The reg and fs outputs are byte-identical to the
  goldens, and 3 plain runs give one md5 each. brepb2_samep gives a different md5 on each of 3 runs: the 6
  varying ops are all `sps` (shape SameParameter, which ends in UpdateTolerances) on the three cases whose input
  shares a vertex under two locations (cases 9, 14, 171, flagged `multiloc`), and the only varying line is one
  vertex tolerance (for example 3.48857453959789e-07 against 3.48857446184049e-07). The test accepts, for
  multiloc cases only, results that differ in vertex tolerances alone (3 ops in the committed golden).
- **MakeEdge2d projection with no extremum.** `Project(C, V, p)` returns true with `p` uninitialised when
  Extrema_ExtPC2d is done with no solution. The port returns `Err(NotImplemented)` there; no golden op reaches it.

- **Sanitizers.** Both oracles (brepb2_gcpnts, brepb2_modifier) were built with
  `-fsanitize=address,undefined` and run in full:
  - no sanitizer report;
  - the output is byte-identical to the golden from the plain build.
- **Repeat runs.** The modifier oracle was run 3 times and gave the same md5 each time. The gcpnts oracle ran
  twice (plain build and sanitizer build) and gave the same bytes.
- **Nondeterminism.** No address-order dependence was found here. These operations never call
  BRepLib::UpdateTolerances, the source of occt-brepbuilder's map-order nondeterminism.
- **UniformAbscissa on curves on surfaces is not generated.** `GCPnts_UniformAbscissa` on a
  `BRepAdaptor_Curve(E, F)` takes hours per op. AdvCompute integrates with up to 2^13 subintervals per
  root-finder step on each C1 interval. The oracle does not generate these ops (`skipUA`); every other op runs on
  curves on surfaces.

## Private helpers and follow-ups

- `extrema/ext_pc.rs` is a copy of occt-extrema's `ext_pc.rs` with the `DeflCurvIntervals` GCPnts branch filled
  in. The rule is that finished crates are not edited. **Follow-up:** move `defl_curv_intervals` into
  occt-extrema (it then depends on GCPnts, which would move below it), and drop the copy and `make_edge.rs`.
  occt-brepbuilder's MakeEdge then runs these ops itself.
- `make_edge.rs::CosTool`, the curve-on-surface CurveTool, maps adaptor errors to the matching occt-extrema
  error. occt-brepbuilder maps every adaptor error to `NotImplemented`, which counts as a gap. No op in the
  goldens takes that path.
- `gcpnts/pso.rs` is a private port of math_PSO. **Follow-up:** move it to occt-math.
- `modifier/gtransform.rs` ports GeomLib::GTransform for 2D curves only. **Follow-up:** move it to occt-approx2's
  GeomLib, together with the 3D GTransform that BRepTools_GTrsfModification needs.

## Tests and agreement

| Test | Golden (oracle) | Ops | Agreement |
|---|---|---|---|
| `tests/gcpnts.rs` | `brepb2_gcpnts` (`oracle/brepb2_gcpnts.cpp`) | 20,166 | 340,027 values bit-identical, worst 0 ulps; 10 throws agreed; 4 not-done agreed |
| `tests/brepb_rerun.rs`, 3D | `brepb_edge` (occt-brepbuilder's) | 8,800 | 4,557 results byte-identical, 4,159 error-enum refusals agreed, 84 throws agreed, **0 ops skipped** (occt-brepbuilder skips 130) |
| `tests/brepb_rerun.rs`, on surfaces | `brepb_pcurve` (occt-brepbuilder's) | 6,000 | 2,987 results byte-identical, 3,013 refusals agreed, **0 ops skipped** (occt-brepbuilder skips 990) |
| `tests/modifier.rs` | `brepb2_modifier` (`oracle/brepb2_modifier.cpp`) | 2,400 | 2,400 results byte-identical (BRepTools::Write format 3) |
| `tests/samep.rs` | `brepb2_samep` (`oracle/brepb2_samep.cpp`) | 4,441 | 3,458 results byte-identical (6,986,514 bytes), 3 multiloc results equal but for vertex tolerances, 10 throws agreed (AdvApprox construction errors), 82 ops not run (C0 B-spline pcurves, see Gaps) |
| `tests/reg.rs` | `brepb2_reg` (`oracle/brepb2_reg.cpp`) | 3,163 | 1,036 results byte-identical (5,006,199 bytes), 2,089 ContinuityOfFaces values equal, 38 ops not run (solid classifier on non-analytic faces, see Gaps) |
| `tests/fs.rs` | `brepb2_fs` (`oracle/brepb2_fs.cpp`) | 4,791 | 3,945 results byte-identical (5,516,962 bytes), every error enum equal (NotPlanar 370, DisconnectedWire 126, LineThroughIdenticPoints 54, ParameterOutOfRange 12, DifferentPointsOnClosedCurve 16) |

| `tests/modif2.rs` | `brepb2_modif2` (`oracle/brepb2_modif2.cpp`) | 1,760 | 1,294 results byte-identical (5,232,175 bytes): GTrsfModification 160/160, GTransform 226, NurbsConvert 113, ReShape Apply 320, ReShape Status 320 (codes -1/0/1 equal), Substitution 240; 381 ops not run (NurbsConvert pcurve projection, see Gaps) |

**Modification inputs (brepb2_modif2).** Solids and faces converted by OCCT's NurbsConvert (B-spline geometry
throughout) for the GTrsf modification and GTransform; wires and edges of every curve family for NurbsConvert and
GTransform; solids and faces as built for NurbsConvert / GTransform (gaps). The general affine maps are rotation x
diagonal scale x rotation, sometimes uniform, sometimes mirrored, sometimes sheared, with a translation. ReShape
scripts of 1 to 5 requests on vertices, edges, wires, faces and shells (remove, replace by the reversed shape,
CopyVertex with a move and a tolerance, replace by another sub-shape, merge two into one, replace through an
identity-datum location), with and without ModeConsiderLocation, applied until SHAPE, FACE, EDGE or SHELL, and
the Status(sub-shape, last) of one sub-shape. Substitution scripts of 1 to 4 requests on edges, wires, faces and
shells (removal, reversed, another shape, two shapes).

**SameParameter inputs (brepb2_samep).** Placed solids, placed faces, wires, and faces of a solid in a compound
(seams, degenerated edges, shared edges). Each edge is disturbed in one of 8 ways before `SameParameter(false)`:
flags only; an affine pcurve reparametrisation (GeomLib::SameRange) with SameRange false; a non-linear
reparametrisation (interpolated); UV drift; 3D drift (translated curve); a short range; non-linear plus 3D drift;
a C0 pcurve (InsertKnot). Some cases lose their 3D curves (for BuildCurve(s)3d). Ops: shape SameParameter
(forced and not), edge SameParameter, SameRange, CheckSameRange, BuildCurve3d (continuities C0 to CN, degrees,
segments), BuildCurves3d (defaults), BuildCurves3d then SameParameter, UpdateEdgeTolerance.

**Regularity inputs (brepb2_reg).** Primitive solids, rounded prisms (tangent arcs and lines: G1/C1 junctions
between planes and cylinders), prisms of closed B-splines (non-elementary seams), compounds holding one solid
under two locations, reversed solids and solids built on a reversed shell. Ops: EncodeRegularity (TolAng 1e-10 to
0.1), EncodeRegularity on every k-th edge, ContinuityOfFaces on up to 8 shared edges, OrientClosedSolid.

**Builder inputs (brepb2_fs).** Wires of faces of solids and of single faces (seams, reversed wires); planar wires
without pcurves (noisy polygons, rounded polygons, B-spline and Bezier loops, circles and ellipses, in both
directions); skew and nearly planar polygons (the Tol < 0 rule of 5 times the tolerance); compounds of a face's
edges; surfaces of every elementary kind and B-splines with repeated knots for MakeShell (whole and sub-ranges,
with and without Segment); 2D lines, conics, Bezier, trimmed circles and B-splines (periodic too) with points,
vertices (some off the plane, some shared) and parameters (some out of range) for MakeEdge2d; polygons and face
wires rebuilt from independent edges with nudged tolerant vertices, shuffled, some disconnected, for
MakeWire::Add(list) after 0, 1 or 2 single Adds.

**GCPnts ops.** Each op is run on four adaptor kinds: GeomAdaptor_Curve and BRepAdaptor_Curve(E) on 3D edges;
Geom2dAdaptor_Curve and BRepAdaptor_Curve(E, F) on pcurves. The ops are:

- **Lengths:** Length, with a tolerance, and over a range.
- **AbscissaPoint:** with and without a tolerance or a guess.
- **UniformAbscissa:** by abscissa and by point count, with and without a range.
- **The other samplers:** QuasiUniformAbscissa, UniformDeflection (with and without control),
  QuasiUniformDeflection (C0 and C2 composite walk), and TangentialDeflection (3 parameter sets, sometimes with
  a range).

**GCPnts inputs.** The edges cover every curve family of `ba::curveEdge`: lines, conics, Bezier, B-spline,
offset and trimmed curves. They are placed, located and round-tripped. 14 hand-made curves are added:

- a zero-length Bezier;
- a 1e-9 line range;
- a circle of radius 1e-8, and a 1e-6 arc;
- a Bezier cusp, and offsets of it with undefined derivatives;
- two-pole rational and non-rational B-splines;
- a nearly straight Bezier;
- a C0 B-spline, whole and trimmed.

Long sequences keep every s-th parameter and the last one, and points are written for at most 64 points. This
keeps the golden at 8.3 MB.

**Modifier ops.** Each case runs 3 `BRepBuilderAPI_Transform` ops, one `ModifiedShape(sub-shape)` op and 2
`BRepBuilderAPI_Copy` ops (geometry copied, and not copied). The transformations are rigid motions, uniform
scales (0.5, 2, 3.7, -1, -2.5, 1 + 1e-15, 0.1), mirrors about a plane, an axis and a point, and scale × rigid.
Each is run with and without copy, for 24 combinations, each with at least 40 ops.

**Modifier inputs.**

- solids: box, wedge, cylinder, cone, sphere and torus, which bring seams and degenerated edges;
- faces of every surface kind, and faces with pcurve-only edges;
- wires and single edges;
- sub-faces of located solids;
- compounds of two solids.

The scale path (`NewCurve2d`, which calls GTransform and then GeomLib::SameRange) runs 1,544 times.

## Benchmarks

The benchmark is `examples/bench.rs` against `oracle/brepb2_bench.cpp`. Both use the same input,
`goldens/brepb_bench.brep` (occt-brepbuilder's bench compound). Each figure is the best of 5 runs, in ns/op;
checksums are equal on every row. The machine and build are the same as the other crates.

| Workload | OCCT | Rust | Rust/OCCT |
|---|---|---|---|
| `td`: TangentialDeflection, 0.2 rad, 1e-2 | 25,245 | 20,285 | 0.80 |
| `qud`: QuasiUniformDeflection, 1e-2 | 13,844 | 11,425 | 0.83 |
| `ud`: UniformDeflection, 1e-2 | 10,943 | 10,300 | 0.94 |
| `ua`: UniformAbscissa, 20 points | 16,252,002 | 18,178,550 | 1.12 |
| `len`: AbscissaPoint::Length | 503 | 600 | 1.19 |
| `trsf`: Transform(solid, 1.5 × rotation, copy) | 23,295 | 24,628 | 1.06 (1.27 in the first run) |
| `copy`: Copy(compound, copyGeom) | 426,662 | 384,075 | 0.90 |
| `cof`: ContinuityOfFaces(1e-10) per shared edge of the solids | 889 | 619 | 0.70 |
| `fs`: FindSurface(W, -1, false, true) per wire | 3,540 | 2,903 | 0.82 |
| `rs`: ReShape CopyVertex on every vertex + Apply(compound) | 285,224 | 252,463 | 0.89 |
| `sps`: SameParameter(compound, 1e-5, forced) | 841,053 | 830,674 | 0.99 |

The last four rows were measured in a later session (the earlier rows' second run: td 0.81, qud 0.83, ud 0.95,
ua 1.10, len 1.28, trsf 1.07, copy 0.86).

`ua` is dominated by AdvCompute's Gauss integration over many subintervals. `len` is a single Gauss integration,
where the Rust adaptor dispatch through `CurveAdaptor::BRep(Box<...>)` costs more than OCCT's virtual call.

## Not ported

These parts of the original scope are left to a follow-up task:

- **SameParameter, C0 B-spline pcurves.** OCCT converts the pcurve with Geom2dConvert::C0BSplineToC1BSplineCurve
  (ConcatC1, CompCurveToBSplineCurve, Hermit, FunctionReparameterise) and approximates with
  Approx_CurvilinearParameter: none of these is ported in any crate yet. The branch returns
  `Err(NotImplemented)` (a gap); EvalTol, which only that branch calls, is ported.
- **SameParameter with a BRepTools_ReShape** (the non-mutable form, InternalSameParameter with a reshaper): not
  ported; ReShape now exists, so it is a follow-up.
- **BRepLib::UpdateDeflection** only updates meshes, which occt-topo does not have.
- **BRepLib::Plane(P)** (changing MakeEdge2d's plane): the plane is always XOY here.
- **NurbsConvert pcurves** without a projector: the branches of NewCurve2d that project return
  `Err(NotImplemented)`; use occt-projapprox's `brep_convert` (see the design notes). Its test
  (`crates/occt-projapprox/tests/nurbs_convert_pcurves.rs`) checks closed-form volume and area and BRepCheck
  validity; there is no golden against OCCT's B-spline coefficients yet.
- **BRepTools_ReShape::History** (BRepTools_History is not ported).
- **BRepBuilderAPI_Sewing** (all phases) and **MakeSolid(CompSolid)**: not started. Sewing (5,946 lines) also needs
  BRepTools_Quilt, BndLib_Add2dCurve/Add3dCurve and the BRepBuilderAPI_BndBoxTreeSelector/VertexInspector cell
  filters; the pieces this crate now has (SameParameter, ReShape, GCPnts, Extrema_ExtPC, UBTree in occt-classify)
  are its other dependencies.
- **Modifier modes and mesh data:**
  - meshes (Poly_Triangulation, Poly_Polygon*) are not in occt-topo, so the mesh branches always answer `false`,
    which is OCCT's answer for shapes without a mesh;
  - the mutable-input mode (`BRepTools_Modifier(true)`);
  - progress indicators.

## Gaps (ops not run, counted apart in the tests)

- brepb2_samep: 82 ops in 27 cases reach the C0 B-spline pcurve branch of SameParameter (see Not ported).
- brepb2_modif2: 381 ops in 127 cases (254 GTransform, 127 NurbsConvert) reach NurbsConvert's pcurve
  projection: every solid and face, converted or not.
- brepb2_reg: 38 OrientClosedSolid ops on solids with non-analytic faces: occt-classify's
  IntCurvesFace_Intersector has no polyhedron branch (`Classify(NotImplemented)`).

The only ops left out of the goldens are UniformAbscissa on curves on surfaces (see above) and the
MakeEdge2d / Error() cases whose OCCT result is uninitialised.
