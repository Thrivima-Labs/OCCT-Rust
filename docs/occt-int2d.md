# occt-int2d: 2D curve/curve intersection

Port of OCCT 8.0.2 `src/ModelingAlgorithms/TKGeomAlgo/{IntRes2d,IntCurve,IntImpParGen,Geom2dInt}` and
`Geom2dAPI_InterCurveCurve`: the intersection of two 2D curves (conics in closed form or through the
implicit/parametric intersector, and freeform curves through polygons and Newton). It depends on occt-gp,
occt-math, occt-geom (Geom2d curves and `Geom2dAdaptor_Curve`), occt-intana (IntAna2d) and occt-bnd (`Bnd_Box2d`).
There is no `unsafe`. OCCT exceptions become `Err(occt_int2d::Error)` (`Domain`, `NotDone`, `Construction`,
`OutOfRange`, `NotImplemented`, plus wrapped gp/geom errors).

The OCCT build we compare with compiles out the `*_Raise_if` checks. The port follows that build: inline header
`throw`s are errors, `Raise_if` checks are not. One example matters in practice: `SET_BOUNDED_DOMAIN` in
IntCurve_IntConicConic.cxx compares `bsup > FirstParameter()` on a domain that has only a last point, which
throws `Standard_DomainError`. About 10% of the parabola/hyperbola goldens are such OCCT exceptions, and the port
returns `Err` on exactly those cases.

## OCCT files → Rust modules

| OCCT | Rust |
|---|---|
| IntRes2d_Position, _TypeTrans, _Situation, _Transition, _IntersectionPoint, _IntersectionSegment, _Domain, _Intersection (.hxx/.lxx/.cxx) | `intres2d.rs`: `Transition`, `IntersectionPoint`, `IntersectionSegment`, `Domain`, `Intersection` (Insert, Append, SetValues, ResetFields, the internal position check) |
| IntCurve_IntConicConic_Tool.*, IntImpParGen.cxx, IntImpParGen_Tool.cxx | `tool.rs` (private): Interval, PeriodicInterval, Determine_Transition_LC, NormalizeOnCircleDomain, NormalizeOnDomain, DeterminePosition, both DetermineTransition overloads |
| IntCurve_IntConicConic.hxx/.lxx/.cxx | `conic_conic.rs`: `IntConicConic` (dispatch, circ/elips, elips/elips, closed-domain copies) |
| IntCurve_IntConicConic_1.cxx | `conic_conic1.rs` (private): lin/lin, lin/circ, circ/circ, lin/elips closed forms with their geometric helpers and a private Extrema_ExtElC2d(Lin2d, Elips2d) |
| IntCurve_IntConicConic.cxx (parabola/hyperbola pairs) | `conic_conic2.rs` (private): lin/parab, lin/hypr, circ/parab, circ/hypr, parab/parab, elips/parab, parab/hypr, elips/hypr, hypr/hypr with SetBinfBsupFromIntAna2d, SET_BOUNDED_DOMAIN and the TOL_EXACT_INTER retry |
| IntCurve_IConicTool, IntCurve_PConic, IntCurve_PConicTool, IntCurve_ProjectOnPConicTool | `pconic.rs`: `IConicTool`, `PConic`, trait `ParCurve` (the parametric-curve tool contract) |
| IntImpParGen_Intersector.gxx (IntCurve_IntImpConicParConic, Geom2dInt_TheIntersectorOfTheIntConicCurveOfGInter) | `imp_par.rs`: `ImpParIntersector`, generic over `ParCurve` |
| math_FunctionSample, math_FunctionAllRoots | `all_roots.rs` (private) |
| Geom2dInt_Geom2dCurveTool; Geom2dInt_TheProjPCurOfGInter (Extrema_GCurveLocator, Extrema_GenLocateExtPC, Extrema_GFuncExtPC in 2D) | `curve_tool.rs`: `CurveTool`, `proj_find_parameter` |
| IntCurve_IntCurveCurveGen.gxx/.lxx (Geom2dInt_GInter), IntCurve_IntConicCurveGen (Geom2dInt_TheIntConicCurveOfGInter), IntCurve_UserIntConicCurveGen (Geom2dInt_IntConicCurveOfGInter), Geom2dAPI_InterCurveCurve | `ginter.rs`: `Conic2d`, `GInter` (ComputeDomain, Perform, composite interval loops), `IntConicCurve`, `InterCurveCurve` |
| IntCurve_IntPolyPolyGen.gxx (two-curve Perform, findIntersect, HeadOrEndPoint, GetIntersection), IntCurve_Polygon2dGen.gxx, IntCurve_DistBetweenPCurvesGen.gxx, IntCurve_ExactIntersectionPoint.gxx, Intf_InterferencePolygon2d, Intf_SectionPoint, Intf_TangentZone | `poly_poly.rs` (private): `IntPolyPoly` and its helpers |

Each module's header comment names its OCCT files.

Points of fidelity that the goldens depend on:

- **Which conic/curve class GInter uses.** `Geom2dInt_GInter`'s `intconicurv` member is
  `Geom2dInt_TheIntConicCurveOfGInter` (IntConicCurveGen: honours its reversed flag, no split on the curve's
  intervals), not `Geom2dInt_IntConicCurveOfGInter` (UserIntConicCurveGen, which splits on C1 intervals and resets
  its member's flag to false). A first port used the latter and swapped transitions on 1536 cases. Both are ported.
- **Rank order of conic pairs.** `conic_conic` reverses the pair when the second conic ranks lower, as
  IntCurve_IntCurveCurveGen does.
- **IntPolyPoly quirks kept as in OCCT.** The recursive Perform in findIntersect passes `(Tol, TolConf)` in the
  `(TolConf, Tol)` slots. Intf_InterferencePolygon2d::Clean's `Only1Seg` is never reset between tangent zones.
  The near-duplicate removal in Intersect shifts the section points but not `parO`/`parT`.
  ExactIntersectionPoint's error flag is sticky for the whole findIntersect. Positions in findIntersect are read
  against the top-level domains, and projections against the current recursive domain.
- **D1 then D2 at the same parameter.** When the tangent-only transition is undecidable, OCCT re-evaluates with D2
  and keeps D2's point. The port does the same, so B-spline points match to the bit.

### Not ported

- `Geom2dAPI_InterCurveCurve(C1, Tol)`: the API wrapper of the self-intersection. Its engine,
  `GInter::perform_self` (`Geom2dInt_GInter::Perform(C, D, TolConf, Tol)` with IntCurve_IntPolyPolyGen's
  one-curve Perform and Intf's auto-interference), is ported, and so is the domain-less overload
  `GInter::perform_self_whole` (`Perform(C, TolConf, Tol)`: the domain from the adaptor's first and last
  parameters with the larger tolerance at both ends, not ComputeDomain's periodic one).
- `IntCurve_IntConicConic` constructors with implicit Perform are plain `new` + `perform_*`. There are no
  separate SetMinNbSamples/GetMinNbSamples on GInter: IntPolyPoly uses OCCT's default of 20.

## Tests and agreement

Six C++ oracles link OCCT 8.0.2 and build with `-O2 -std=c++17 -ffp-contract=off`. Their cases come from
splitmix64 (`oracle::Rng`) and favour hard cases: tangencies, coincident and nearly coincident curves (offsets
1e-9 to 1e-3), end points on the other curve, degenerate radii, domains with one end, closed domains starting
anywhere, and tolerances from 1e-9 to 1e-3. Every number in the result is compared: points (coordinates,
parameters), transitions (position, type, tangent flag, situation, opposite flag), segments (opposite flag, ends).
The structure (counts, kinds, done/exception) must match exactly.

| golden | oracle | what | cases | points | segments | values | result |
|---|---|---|---|---|---|---|---|
| int2d_conic | int2d_conic.cpp | IntConicConic lin/lin, lin/circ, circ/circ, lin/elips, circ/elips, elips/elips | 11900 | 5182 | 2270 | 38788 | 0 ulps |
| int2d_conic2 | int2d_conic2.cpp | IntConicConic with parabolas/hyperbolas (all 9 pairs) | 4000 (425 OCCT exceptions) | 2392 | 157 | 10824 | 0 ulps |
| int2d_ginter | int2d_ginter.cpp | Geom2dAPI_InterCurveCurve: conic/conic, conic/freeform, coincident, tangent, parabola/hyperbola | 5100 | 5105 | 360 | 23300 | 0 ulps |
| int2d_polypoly | int2d_polypoly.cpp | Geom2dAPI_InterCurveCurve freeform/freeform: random, overlapping/reversed/shifted copies, mirrored tangencies, shared ends, offset curves | 3460 | 34329 | 2865 | 160236 | 0 ulps |
| int2d_self | int2d_self.cpp | Geom2dInt_GInter::Perform(C, D, TolConf, Tol), one curve's self-intersections: random B-splines and Beziers, looped and retraced curves, folded offsets, trimmed circles, whole and part domains, tolerances 1e-10 to 1e-5; plus 370 cases of the domain-less Geom2dInt_GInter(C, TolConf, Tol) on bounded adaptors | 1690 | 858 | 455 | 7072 | 0 ulps |
| int2d_polyself | int2d_polyself.cpp | the same self-intersection with the domain from ComputeDomain, as BRepCheck_Wire calls it: random open, periodic and rational Beziers and B-splines, cubic Bezier loops, figure-eights and circles interpolated as periodic B-splines, curves doubling back | 2000 | 3528 | 939 | 21624 | 0 ulps |

In total: 28150 cases, 261844 values, all bit-identical (0 ulps), with 0 structure mismatches. The tests
(`tests/conic.rs`, `tests/ginter.rs`, `tests/self_inter.rs`, `tests/polyself.rs`) use `occt_testkit::Agreement` with a 0-ulp budget. `INT2D_GOLDEN=<name>
INT2D_CASE=<n> cargo test -p occt-int2d --test ginter ginter_one -- --nocapture` prints one case.

Regenerate a golden with `make -C oracle bin/<name> && oracle/bin/<name> > goldens/<name>.json`.

## Benchmarks

`cargo run --release -p occt-int2d --example bench` against `oracle/bin/int2d_bench`. The inputs are identical
(N = 1024 random cases each), the checksums agree to the last digit, and the times are ns per operation on this
machine (one run each, so ±10% noise):

| op | OCCT | Rust |
|---|---|---|
| cc_lin_lin | 92.7 | 48.7 |
| cc_lin_circ | 300.0 | 295.2 |
| cc_circ_circ | 570.8 | 611.4 |
| cc_lin_elips | 356.6 | 282.3 |
| cc_circ_elips | 3611.1 | 2915.7 |
| cc_elips_elips | 4840.9 | 3552.6 |
| cc_lin_parab | 1238.8 | 800.3 |
| cc_lin_hypr | 2159.2 | 1883.6 |
| cc_circ_parab | 2291.8 | 1653.9 |
| cc_elips_hypr | 2964.9 | 2444.7 |
| cc_parab_hypr | 4556.0 | 3701.0 |
| api_bspl_line | 5625.8 | 3069.8 |
| api_bspl_circle | 6066.8 | 3565.9 |
| api_line_circle | 947.2 | 395.2 |
| api_bspl_bezier | 30243.0 | 24180.9 |

Rust is as fast as OCCT or faster on every operation. cc_circ_circ and cc_lin_circ are within run-to-run noise:
an earlier run gave 683/635 and 310/307.

## Gaps and follow-ups

- **math_FunctionSample / math_FunctionAllRoots** are ported privately in `all_roots.rs`. They belong in
  occt-math.
- **Extrema 2D point/curve** (Extrema_GCurveLocator, Extrema_GenLocateExtPC, Extrema_GFuncExtPC on
  Adaptor2d_Curve2d) is ported privately in `curve_tool.rs`, and **Extrema_ExtElC2d(Lin2d, Elips2d)** in
  `conic_conic1.rs`. They belong in occt-extrema.
- **Intf** (InterferencePolygon2d, SectionPoint, TangentZone) is private in `poly_poly.rs` and covers the
  two-polygon case and one polygon against itself. A shared Intf crate would also need the 3D polygon/polyhedron classes.
- No goldens cover `IntConicCurve` (the UserIntConicCurveGen class) on its own, apart from what GInter exercises.
  GInter uses only IntConicCurveGen.
- Offset curves are covered only in int2d_polypoly (an offset of a Bezier), so OffsetCurve in other roles is
  tested only through that path.
