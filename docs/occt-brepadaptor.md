# occt-brepadaptor: BRepAdaptor, Adaptor3d_CurveOnSurface, swept adaptors, BRepTools_WireExplorer

`crates/occt-brepadaptor` ports the adaptors that OCCT 8.0.2's topological algorithms evaluate edges and faces
through: BRepAdaptor_Curve (an edge's 3D curve or its curve on a surface, in the edge's location),
BRepAdaptor_Curve2d, BRepAdaptor_Surface (restricted to the face's UV box or not), BRepAdaptor_CompCurve (a wire as
one curve), Adaptor3d_CurveOnSurface in full (kind recognition, end-of-range surfaces, interval splitting at the
surface's knots with function roots), GeomAdaptor_TransformedCurve / _TransformedSurface,
GeomAdaptor_SurfaceOfLinearExtrusion / _SurfaceOfRevolution, and BRepTools_WireExplorer. Against OCCT 8.0.2 on
random shapes read from `.brep` text: 5,373 records, **1,494,428 values, all bit-identical (0 ulps)**, 6,798
throwing queries agreed one for one.

## Design notes

- OCCT's abstract adaptor classes become closed enums over the concrete adaptors: `Curve2dAdaptor` (Adaptor2d_Curve2d:
  Geom2dAdaptor_Curve, Adaptor2d_Line2d), `CurveAdaptor` (Adaptor3d_Curve: GeomAdaptor_Curve, CurveOnSurface,
  TransformedCurve, BRepAdaptor_Curve, CompCurve) and `SurfaceAdaptor` (Adaptor3d_Surface: GeomAdaptor_Surface,
  TransformedSurface, extrusion, revolution). Handles become owned values (`Box` where recursive); `Clone` is
  OCCT's ShallowCopy (the geometry handles are `Arc`s).
- BRepAdaptor_Curve derefs to `TransformedCurve` and BRepAdaptor_Surface to `TransformedSurface`, as the OCCT classes
  inherit them; the edge / face is kept beside (`edge()`, `face()`, `tolerance()`).
- Caches that OCCT keeps in mutable members (CurveOnSurface's intervals, TransformedSurface's lazily built adaptor of
  the transformed surface) are `RefCell` / `OnceCell`: the adaptors are `Send`, not `Sync`.
- BRepTools_WireExplorer lives here (`wire_explorer.rs`) because BRepAdaptor_CompCurve walks wires with it; it is
  public, and occt-classify uses it.

## OCCT files and Rust modules

| OCCT 8.0.2 | Rust | Notes |
|---|---|---|
| Adaptor2d_Line2d | `adaptor2d.rs` (`Line2dAdaptor`) | the Line variant of `Curve2dAdaptor` |
| Adaptor2d_Curve2d (interface) | `adaptor2d.rs` (`Curve2dAdaptor`) | |
| Adaptor3d_CurveOnSurface, Adaptor3d_InterFunc | `curve_on_surface.rs` (`CurveOnSurface`) | EvalKPart, EvalFirstLastSurf, Locate1Coord / Locate2Coord / FindBounds / Hunt, AddIntervals with math_FunctionRoots, D0–D3, DN, Intervals, Trim, the gp accessors |
| GeomAdaptor_TransformedCurve | `curve.rs` (`TransformedCurve`) | eval then transform; conics, Bezier, B-spline, offset accessors transformed |
| Adaptor3d_Curve (interface) | `curve.rs` (`CurveAdaptor`) | |
| GeomAdaptor_TransformedSurface | `surface.rs` (`TransformedSurface`) | bounds, continuity, intervals, closure and resolution of the untransformed adaptor; gp objects, B-spline / Bezier, UTrim / VTrim of the lazily built transformed one |
| GeomAdaptor_SurfaceOfLinearExtrusion | `surface.rs` (`SurfaceOfLinearExtrusionAdaptor`) | GetType recognition (plane, cylinder), D0–D3, DN through Geom_ExtrusionUtils |
| GeomAdaptor_SurfaceOfRevolution | `surface.rs` (`SurfaceOfRevolutionAdaptor`) | Load(Ax1) frame (myAxeRev), GetType recognition (plane, cylinder, cone, sphere, torus), D0–D3, DN through Geom_RevolutionUtils |
| Adaptor3d_Surface (interface) | `surface.rs` (`SurfaceAdaptor`) | |
| BRepAdaptor_Curve, BRepAdaptor_Curve2d, BRepAdaptor_Surface | `brep.rs` | |
| BRepAdaptor_CompCurve | `comp_curve.rs` (`CompCurve`) | Prepare / InvPrepare, Forward detection, Edge(U), Intervals, Trim |
| BRepTools_WireExplorer | `wire_explorer.rs` (`WireExplorer`) | Init (face tolerances on cones and free-form surfaces), Next (the degenerated, double and smallest-angle selections), Orientation |

Used from other crates: occt-geom (GeomAdaptor_Curve / _Surface, Geom2dAdaptor_Curve, curves and surfaces), occt-topo
(shapes, BRep_Tool, TopExp, the `.brep` reader in the tests), occt-math (math_FunctionRoots), occt-bnd
(BRepTools::UVBounds for the restriction).

## How bit-identity is kept

- Same operation order as OCCT throughout; the oracles are built with `-ffp-contract=off`.
- `std::pow(d, N)` in BRepAdaptor_CompCurve::DN is `powf`, not `powi` (they differ in the last bit).
- In GeomAdaptor_SurfaceOfRevolution::Load the fallback X direction is `(Oz ^ gp_Vec(PP - O)) ^ Oz` with gp_Dir
  operands: the vector is normalised to a gp_Dir first and each cross product is normalised (gp_Dir::Crossed).
- Transformed results are evaluated first, then transformed (TransformedCurve / TransformedSurface skip the
  transformation when it is the identity form, as OCCT does).

## Exceptions and the release build

The oracle is the release OCCT (`-DNo_Exception`), so `*_Raise_if` checks are compiled out; real `throw`s are kept.
The port returns `Err` where OCCT throws:

- BRepAdaptor_Curve(E) on an edge with neither a 3D curve nor a pcurve: `NullObject("BRepAdaptor_Curve::No
  geometry")`; (E, F) without a pcurve or face surface: `NullObject` (OCCT's Geom2dAdaptor_Curve / GeomAdaptor_Surface
  Load).
- Adaptor3d_CurveOnSurface::DN for N > 3 (`NotImplemented("…EvalDN")`, 6,771 agreed cases), Hunt / EvalFirstLastSurf
  `NotImplemented` throws.
- GeomAdaptor_SurfaceOfRevolution::Load when the meridian lies on the axis: `Construction` (27 agreed cases).
- BRepTools_WireExplorer::Orientation when the vertex is not on the edge: `NoSuchObject`.

Accessors guarded only by `Raise_if` (Line() on a non-line, Period() on a non-periodic curve, …) keep the checks in
Rust and return `Err`; the oracles call them only where the precondition holds.

## Faithful quirks kept on purpose

- BRepTools_WireExplorer::Init: when no vertex of the wire is a free FORWARD start, the start vertex is the first
  vertex of the *last* edge visited by the vertex-map loop (OCCT's `V1` keeps its last value).
- BRepAdaptor_CompCurve: knots are 0, 1, 2, … one unit per non-degenerated edge; Continuity is C0 as soon as there are
  two curves; Prepare's `PTol * 1e-9` threshold.
- BRepAdaptor_Surface(F, true) loads with tolerances 0; TransformedSurface's UTrim / VTrim return plain
  GeomAdaptor_Surfaces of the transformed surface.

## OCCT undefined behaviour excluded from the goldens

The three oracles were built with `-fsanitize=address,undefined` and run in full: no report, and output identical
to the release build. Cases that would read past OCCT's arrays (Hunt / knot indexing) are not reached by OCCT 8
because it throws first; the port returns `NotImplemented` there too.

## Private helpers and follow-ups

- Private copies of these adaptors exist in other crates and should move to this one (not edited here):
  occt-gprop `adaptor.rs` / `curve_adaptor.rs` (BRepAdaptor_Surface, Geom2dAdaptor_Curve stand-ins), occt-bnd
  `brep_bnd_lib.rs` (BRepAdaptor_Curve / _Surface accessors and a partial EvalKPart for pcurve-only edges), occt-prim
  `prism.rs` (GeomAdaptor_SurfaceOfLinearExtrusion GetType / Plane / Cylinder) and `sweep.rs` (BRepAdaptor_Curve for
  BRepLProp continuity).
- `BRep_Tool::CurveOnSurface` of an edge that has no pcurve on a plane projects the 3D curve (CurveOnPlane); when OCCT
  needs ProjLib's approximation there occt-topo returns no pcurve, so BRepAdaptor_Curve(E, F) fails where OCCT
  succeeds. The oracle only pairs faces with edges whose pcurve is stored or projects exactly (occt-extrema gap).

## Tests and agreement

`cargo test --release -p occt-brepadaptor` (goldens from `oracle/badapt_*.cpp`, shapes generated in
`oracle/badapt_common.hxx`, written with BRepTools::Write and read back by both sides):

| Golden | What | Records | Values | Bit-identical | Worst | Throws agreed |
|---|---|---|---|---|---|---|
| badapt_curve | BRepAdaptor_Curve(E), (E, F), BRepAdaptor_Curve2d on 180 shapes: solids, elementary / B-spline / extrusion / revolution faces, faces with free pcurve-only edges (iso lines, lines across knots and out of the box, circles on planes, B-spline pcurves), wires, located; edges without geometry | 3,223 | 548,284 | 100% | 0 ulps | 6,771 |
| badapt_surf | BRepAdaptor_Surface (restricted and not) on 90 shapes; extrusion and revolution adaptors on BRepAdaptor_Curve bases, axes chosen to hit plane, cylinder, cone, sphere, torus recognition and the confused-meridian error | 592 | 723,119 | 100% | 0 ulps | 27 |
| badapt_comp | BRepTools_WireExplorer with and without face, BRepAdaptor_CompCurve whole (incl. Edge(U), Trim) and constructed on a sub-range, on shuffled / flipped / open wires of lines, arcs and B-splines, and solids' wires (seams, poles, apexes) | 1,558 | 223,025 | 100% | 0 ulps | 0 |

Each record runs a fixed query sequence (bounds, continuity, NbIntervals / Intervals for C0–CN, closure, period,
type, resolution, D0–D3 and DN at 5 parameters or on a 4×4 grid, the gp object / B-spline data, Trim / UTrim / VTrim);
a throwing query is recorded by its id, and both sides must fail on the same ids.

## Benchmarks

`oracle/bin/badapt_bench` and `cargo run --release -p occt-brepadaptor --example bench`, same shapes
(`goldens/badapt_bench.brep`: 117 edges with 3D curves, 40 faces, 173 stored pcurve pairs, 40 wires), best of 5,
equal checksums:

| Workload | Rust ns/op | OCCT ns/op | OCCT / Rust |
|---|---|---|---|
| curve_init: BRepAdaptor_Curve(E) | 50.3 | 43.0 | 0.85 |
| curve_d1 | 19.7 | 25.3 | 1.28 |
| cos_init: BRepAdaptor_Curve(E, F) | 335.1 | 437.2 | 1.30 |
| cos_d2 (CurveOnSurface D2) | 65.0 | 60.0 | 0.92 |
| cos_nbint: init + NbIntervals(C2) | 853.1 | 1243.4 | 1.46 |
| surf_init: BRepAdaptor_Surface(F) | 502.5 | 690.7 | 1.37 |
| surf_d1 | 33.2 | 36.0 | 1.08 |
| wexp: WireExplorer walk | 1615.4 | 1886.7 | 1.17 |
| comp_d0: CompCurve + D0 | 68.6 | 86.8 | 1.27 |

## Not ported

- BRepAdaptor_CompCurve with the arc-length parametrisation (IsAC = true, GCPnts_AbscissaPoint::Length):
  `NotImplemented`.
- Adaptor2d_OffsetCurve, Adaptor3d_IsoCurve, Adaptor3d_HVertex / TopolTool (not needed by the current users).
- BRepTools_WireExplorer on wires whose only free ends are infinite edges: OCCT picks from an NCollection_Map in hash
  order; the port takes insertion order (not exercised by the oracle).
- Adaptor3d_CurveOnSurface over an `Adaptor2d_Line2d` is implemented but only tested through Geom2dAdaptor_Curve
  pcurves.
