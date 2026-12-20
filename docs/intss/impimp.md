# IntPatch_ImpImpIntersection (quadric / quadric and torus)

The intersection of two quadric patches (plane, cylinder, cone, sphere, torus) as IntPatch_Intersection calls it:
OCCT 8.0.2's `IntPatch_ImpImpIntersection.cxx` with its four `IntPatch_ImpImpIntersection_*.gxx` parts, all ported.

## Ported files -> modules (`crates/occt-intss/src/intpatch/impimp/`)

| OCCT | Rust |
|---|---|
| IntPatch_ImpImpIntersection.cxx: constructor, Perform, SetQuad, accessors | `mod.rs`: `ImpImpIntersection`, `IntStatus` |
| IntPatch_ImpImpIntersection_0.gxx: IntersectionWithAnArc, Recadre, PutPointsOnLine, MultiplePoint, PointOnSecondDom, FindLine, SingleLine, ProcessSegments, IsRLineGood, ProcessRLine | `restrict.rs` |
| IntPatch_ImpImpIntersection_2.gxx: IntPP, IntPCy, IntPSp, IntPCo, IntPTo, ProcessBounds | `analytic.rs` |
| IntPatch_ImpImpIntersection_3.gxx: IntCySp, IntCyCo, IntCoCo, ExploreCurve, IntCoSp, IntSpSp, IntCyTo/CoTo/SpTo/ToTo, TreatResultTorus, AdjustToSeam, SeamPosition | `analytic.rs` |
| IntPatch_ImpImpIntersection_4.gxx: cylinder/cylinder (ComputationMethods, stCoeffsValue, WorkWithBoundaries, CyCyAnalyticalIntersect, CyCyNoGeometric, StepComputing, SeekAdditionalPoints, AddPointIntoWL, BoundariesComputing, CriticalPointsComputing, IntCyCy) | `cycy.rs` |
| GLine/ALine construction helpers | `api.rs` |
| The Extrema_ExtPC that IsRLineGood runs on an ellipse/parabola/hyperbola GLine | `extpc.rs` |
| The calls of IntPatch_TheSOnBounds + IntPatch_ArcFunction, IntPatch_HInterTool::Project | `search.rs` (thin adapter on `intstart::search_on_boundaries`, `intpatch::arc_function`, `intpatch::hinter_tool`) |

Public API: `ImpImpIntersection::{new, with, perform(s1, &mut d1, s2, &mut d2, tol_arc, tol_tang, is_req_to_keep_rline)
-> Result<()>, is_done, get_status, is_empty, tangent_faces, opposite_faces, nb_pnts, point(i), nb_lines, line(i),
lines(), points()}`. `perform` returns `Err` exactly where OCCT throws (the object is then left as OCCT leaves it,
status Fail); accessors return `Err(NotDone)` / `Err(Domain)` (OppositeFaces without TangentFaces) like OCCT.

## Design notes

- Lines are the model's `Line` enum (`G`, `A`, `R`, `W`); OCCT's down-casts become `as_*_mut`.
- Handle identity (arcs, vertices) is `Arc::ptr_eq`; the arc found on a vertex is compared by identity as OCCT does.
- Variables OCCT declares once and reuses across loop iterations are kept at the same scope, because the reused
  objects keep state that later iterations read: `IntPatch_Point::SetValue(P, Tol, Tangent)` resets the domain and
  vertex flags but not the arcs, transitions or parameters; `IntSurf_Transition::SetValue` keeps fields it does not
  set. So `TRest`/`TArc`/`Transline`/`Transarc` live at function scope in PutPointsOnLine, ProcessSegments and
  ProcessRLine, the vertex in PutPointsOnLine stays from one point to the next, `ptsol` in ProcessBounds and
  `ptvtx` in ProcessSegments are reused.
- WLines built by the cylinder/cylinder code are owned values moved into the result; AddBoundaryPoint works on the
  line's `LineOn2S`.
- OCCT's analytic functions return `bool` (false = failure, no throw): they return `Result<bool>`; `Err` carries a
  real OCCT throw (or an error of an evaluation that cannot fail in OCCT).

## Bit-identity

All 3,901 oracle pairs agree with 0 ulps on every value. The operation order of OCCT is kept everywhere; the
trigonometry of the cylinder/cylinder part uses `occt_gp::sin_cos` exactly where the release `libTKGeomAlgo.so`
calls `sincos` (U1/U2 in CylCylComputeParameters' V1/V2 overload and the CyCyNoGeometric step matrix; checked with
objdump on an -O3 No_Exception build of the .cxx, same sincos/cos/acos counts as the shipped library); the other
parts have no direct trigonometry (ElCLib/ElSLib carry their own).

## Exceptions vs release OCCT

Release OCCT is built with No_Exception: the `*_Raise_if` checks are compiled out, explicit `throw`s stay.
- Perform: `Standard_ConstructionError` for a surface that is not a quadric or torus (`Err(Construction)`).
- stCoeffsValue: `Standard_Failure` when the axes are parallel (|det| < Precision::Angular) (`Err(Failure)`).
- IntCyCy: "Wrong intersection type!" for a parabola or hyperbola from IntAna (`Err(Failure)`).
- gce_MakeLin in IntCoCo's common generatrix (`Err(NotDone)` when the points coincide).
- `Standard_DivideByZero_Raise_if` in CylCylComputeParameters is compiled out: no error, as in release.

## Faithful quirks

- IntCyCo builds the IntAna points with `Quad1.Parameters` for both U2,V2 and U1,V1 (OCCT does).
- IntCoTo does not set bEmpty, so Perform never returns early for cone/torus.
- `GLine::Replace` appends (model port); PutPointsOnLine relies on that.
- ProcessBounds would loop forever on a non-analytic line (OCCT); it is only called on ALines, so the branch is
  unreachable and not reproduced.
- Two vertices are put on circles/ellipses without vertices, both evaluated at parameter 0, the second given 2*pi.
- BoundariesComputing's `mB <= -mB - 1` (probably meant `-mC - 1`), AddPointIntoWL's period shift applied only to the
  bound check, SeekAdditionalPoints(start 2, end 1) doing nothing, `aMinCriticalParam` never updated: kept.

## OCCT UB / cases kept out

ASan (`oracle/intss_impimp_asan.sh`, ImpImp + SOnBounds + ArcFunction + HInterTool + data model + IntSurf_Quadric +
IntAna_QuadQuadGeo/IntQuadQuad/Curve compiled with -fsanitize=address): clean on all four parts, output equal to
the goldens. Two generated pairs are left out of the goldens because OCCT spends 20 s (cyl/cyl, part 3 #4) and
119 s (cone/cone, part 1 #32) in IntPatch_TheSOnBounds on unbounded arcs; not UB, just too slow for a test.

## Private helpers that belong elsewhere

- `extpc.rs`: Extrema_ExtPC on a conic built from a GLine (GeomAdaptor_Curve over Geom_Ellipse/Parabola/Hyperbola);
  occt-extrema has the algorithm, only the glue is here.
- `cycy.rs`: `brent` (OCCT 8's MathRoot::Brent header template, used by AddBoundaryPoint; occt-math lacks it),
  `insertion_sort` (libstdc++ std::sort for <= 16 elements), unchecked `dir`/`vec_angle`, `real_to_int`.

## Tests and agreement

`oracle/intss_impimp.cpp` calls IntPatch_ImpImpIntersection directly on GeomAdaptor_Surface + Adaptor3d_TopolTool
(intss_common.hxx surfaces and line dump). Every ordered pair of types, 8 construction modes weighted to hard cases
(independent; coaxial/shifted; tangent inside/outside with offsets 0 and 1e-12..1e-5, and 1e3 times larger;
coincident with same/opposite normal; through an apex/pole/centre; perpendicular crossing axes; skew axes), domains
unbounded, trimmed, or trimmed across the seam, TolArc in {1e-7, 1e-6, 1e-4}, TolTang in {1e-7, 1e-8, 1e-6},
theIsReqToKeepRLine both ways. Compared: status, IsDone, IsEmpty/TangentFaces/OppositeFaces (with throws), every
point and line: type, tangency, transitions and situations, iso flags, GLine geometry, ALine bounds, RLine arcs,
parameters and polygon, WLine points/periods/arcs/creating way/purge flag, first/last indices, every vertex (3D point,
parameters on both surfaces and on the line, tolerance, tangency, multiplicity, per side: on-domain, arc by index,
parameter on arc, both transitions, vertex point and orientation).

| golden | pairs | values | bit-identical | worst ulps | lines | vertices | WLine points | throws agreed |
|---|---|---|---|---|---|---|---|---|
| intss_impimp (plane/cylinder/sphere) | 1,440 | 53,342 | 100% | 0 | 1,314 | 3,980 | 0 | 0 |
| intss_impimp_ct (cone or torus) | 2,232 | 107,865 | 100% | 0 | 2,686 | 8,090 | 0 | 1 |
| intss_impimp_cycy (cyl/cyl) | 130 | 437,674 | 100% | 0 | 275 | 594 | 61,564 | 0 |
| intss_impimp_cycy2 (cyl/cyl, 2nd seed) | 99 | 449,771 | 100% | 0 | 276 | 609 | 63,270 | 0 |
| total | 3,901 | 1,048,652 | 100% | 0 | 4,551 | 13,273 | 124,834 | 1 |

Line kinds seen: lines, circles, ellipses, parabolas, hyperbolas, analytic lines, walking lines (cyl/cyl), 219
restriction lines; 158 TangentFaces cases (both orientations); 693 Fail statuses (tori in general position).
`cargo test --release -p occt-intss --test intss_impimp` (0.3 s).

## Not ported

Nothing in the class. The `INTPATCH_IMPIMPINTERSECTION_DEBUG` dumps are dropped.

## Follow-ups

- Move `brent` to occt-math, the conic ExtPC glue to occt-extrema.
- The two slow OCCT cases could be compared in an ignored test.
