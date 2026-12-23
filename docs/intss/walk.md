# IntImp and IntWalk_PWalking: marching along a parametric/parametric intersection

`crates/occt-intss/src/intimp/` ports the IntImp generics that IntWalk instantiates for two Adaptor3d_Surface
(`ModelingAlgorithms/TKGeomAlgo/IntImp`), and `crates/occt-intss/src/intwalk/pwalking*.rs` ports
IntWalk_PWalking (`IntWalk_PWalking.cxx`, about 4,100 lines). PWalking marches from a start point along the
intersection of two parametric surfaces; IntPatch_PrmPrmIntersection calls it from the IntPolyh start points and turns
each line into a WLine.

## Ported files and Rust modules

| OCCT | Rust |
|---|---|
| IntImp_ConstIsoparametric.hxx, IntImp_ComputeTangence.cxx (ChoixRef, ComputeTangence) | `intimp/mod.rs`: `ConstIsoparametric`, `choix_ref`, `compute_tangence` |
| IntImp_ZerParFunc.gxx/.lxx as IntWalk_TheFunctionOfTheInt2S | `intimp/zer_par_func.rs`: `ZerParFunc` (math_FunctionSetWithDerivatives) |
| IntImp_Int2S.gxx/.lxx as IntWalk_TheInt2S | `intimp/int2s.rs`: `Int2S` |
| (counting hook) | `intimp/eval.rs`: every surface Value/D1/D2 of the walk goes through here (thread-local counters) |
| IntWalk_PWalking.cxx: constructors, Perform, PerformFirstPoint, ComputePasInit, MaxStep, accessors, RepartirOuDiviser, TestDeflection, TestArret, AddAPoint/RemoveAPoint | `intwalk/pwalking.rs`: `PWalking`, `StatusDeflection` |
| ExtendLineInCommonZone | `intwalk/pwalking_extend.rs` |
| DistanceMinimizeByGradient, DistanceMinimizeByExtrema, HandleSingleSingularPoint, SeekPointOnBoundary, PutToBoundary, SeekAdditionalPoints, and the file-static IsTangentExtCheck, SQDistPointSurface, IsParallel, AdjustToDomain, Borders | `intwalk/pwalking_boundary.rs` |
| Extrema_GenLocateExtPS + Extrema_FuncPSNorm (used by SQDistPointSurface / IsTangentExtCheck) | `intwalk/pwalking_extrema.rs`: a private copy (see below) |

`intwalk/mod.rs` also has the `TheFunctionOfTheInt2S` and `TheInt2S` aliases; it is left open for IWalking.

## Public API (for IntPatch_PrmPrmIntersection)

```rust
use occt_intss::intwalk::PWalking;
let mut pw = PWalking::new(&s1, &s2, tol_tangency, epsilon, deflection, increment)?;   // ctor (6 args)
pw.perform(&[u1, v1, u2, v2])?;                                    // Perform(ParDep)
pw.perform_bounded(&par, u1min, v1min, u2min, v2min, u1max, v1max, u2max, v2max)?;
let pw = PWalking::with_start(&s1, &s2, tt, eps, defl, incr, u1, v1, u2, v2)?;     // ctor with a start point
pw.perform_first_point(&par)? -> Option<PntOn2S>;                  // PerformFirstPoint
pw.is_done(); pw.nb_points()?; pw.value(i)?; pw.line()? -> &LineOn2S; pw.is_closed()?;
pw.tangent_at_first()?; pw.tangent_at_last()?; pw.tangent_at_line()? -> (Dir, index); pw.max_step(i)?;
pw.put_to_boundary(&s1, &s2)?; pw.seek_additional_points(&s1, &s2, min_nb_points)?;
pw.distance_minimize_by_gradient(..); pw.distance_minimize_by_extrema(..); pw.handle_single_singular_point(..);
pw.seek_point_on_boundary(..);
```

`s1`, `s2` are `crate::adaptor::Surface`. Accessors that OCCT guards with `StdFail_NotDone` return
`Error::NotDone` when the walk is not done; `max_step` outside 0..3 is `Error::OutOfRange`. `Int2S::point`,
`is_tangent`, `direction*` return `Error::Domain`/`NotDone` where IntImp_Int2S.lxx throws in release
(the `_unchecked` variants exist for the walk's own use where OCCT does not check).

## Design notes

- The C++ `switch` on the deflection status inside the walk loop uses `break` (leave the switch: those arms all set
  `Arrive`) and `continue` (next loop turn). The port keeps that control flow with a labeled block `'sw` and a labeled
  loop `'walk`; the arms that fall through to `OK` set a flag.
- `std::max`/`std::min` are `smax`/`smin` (same NaN behaviour as the C++ ternaries).
- The file statics `CosRef2D = cos(pi/9)`, `AngRef2D = pi/2`, `d = 7` are kept.
- DistanceMinimizeByGradient evaluates only the points of its trial steps (`eval::d1_point`, the point of D1 to the
  last bit); OCCT works out the tangents too and does not use them. Once a step fails right after the gradient was
  worked out, all the rounds that are left repeat it, so they are skipped and only counted.
- SeekAdditionalPoints looks into several gaps at the same time when it runs inside a parallel loop. The points
  enter the line in OCCT's order, so it is the same for any number of threads.
- PWalking owns its Int2S; each `math_FunctionSetRoot` is created where OCCT creates it (default 100 iterations in
  PWalking; 15 in the Int2S constructor that takes a start point).

## Bit identity

All doubles compared are bit-identical (table below): every line point (x, y, z, u1, v1, u2, v2) of every walk and
of PutToBoundary + SeekAdditionalPoints after it, MaxStep, TangentAtLine, the PerformFirstPoint points, Int2S points
and directions, and the minimiser outputs. The number of surface evaluations (Value, D1, D2, counted in the oracle
by a forwarding Adaptor3d_Surface around GeomAdaptor_Surface and in the port by `intimp::eval`) is equal in every
case, so the port takes the same path, iteration for iteration. A mutation check (the deflection estimate divided by
8.0001 instead of 8) makes the test fail on 91 of 353 walks, so the comparison is sensitive.

## Exceptions vs release OCCT

- Release OCCT is built with No_Exception; the explicit `throw`s of IntImp_Int2S.lxx and the `StdFail_NotDone`
  guards of PWalking stay in release, and map to `Err` as above. Adaptor/Geom evaluation errors propagate as
  `Error::Adaptor`/`Geom`.
- No case in the goldens throws in OCCT (0 errors to agree on).

## Faithful quirks kept

- Int2S::Perform re-framing uses `ChoixRef(Nc)` with OCCT's index mapping, and does not refresh `Duv` after the second
  Perform.
- ComputeTangence writes into the caller's UV array (UVd).
- The Int2S constructor without a start point leaves `tangent` uninitialised in OCCT; the port sets `false` (it is
  always written before it is read on the paths OCCT takes). ZerParFunc's `chxIso` likewise starts as `UIso1`.
- Dead stores in Perform and ExtendLineInCommonZone (parameters saved and restored that are then overwritten) are kept.

## OCCT UB

ASan run (`oracle/intss_walk_asan.sh`: IntWalk_PWalking, IntWalk_TheInt2S, IntWalk_TheFunctionOfTheInt2S,
IntImp_ComputeTangence, math_FunctionSetRoot, math_NewtonFunctionSetRoot, Extrema_GenLocateExtPS and
Extrema_FuncPSNorm compiled in with -fsanitize=address): both goldens clean, output identical to the goldens.

## Private helpers that belong elsewhere

- `pwalking_extrema.rs` copies Extrema_GenLocateExtPS / Extrema_FuncPSNorm from `crates/occt-extrema2`
  (`gen_locate_ext_ps`), routed through `intimp::eval` so evaluations are counted. occt-intss does not depend on
  occt-extrema2; swap the copy for that module when the dependency is added (keep the counting by wrapping it, or
  drop evaluation counts from the comparison).

## Tests and agreement

`crates/occt-intss/tests/intss_walk.rs` against `goldens/intss_walk.json` (9.1 MB) and
`goldens/intss_walk_hard.json` (4.3 MB) from `oracle/intss_walk.cpp` (`make -C oracle bin/intss_walk`, then
`oracle/bin/intss_walk 16` and `oracle/bin/intss_walk 12 hard`). Surfaces go through JSON (planes, cylinders, cones,
spheres, tori, B-spline and Bezier patches, rational and U-periodic ones, whole or trimmed with
GeomAdaptor_Surface(S, U1, U2, V1, V2)). 13 families: random pairs; plane/cylinder ellipses over the seam;
perpendicular cylinders with equal radii (singular points) or radii off by 1e-9..0.2; Viviani (sphere and a cylinder
through its pole); cone/plane through the apex; torus with plane or cylinder (several branches); B-spline bumps with a
tilted sheet or plane; Bezier/Bezier; sphere or cylinder tangent or nearly tangent to a plane (gap 0..0.05, start at
the tangency point, sometimes perturbed); sphere/sphere; trimmed pairs; the start-point constructor; Perform with
bounds. Start points from a sign change of the signed distance along random UV segments, bisected, sometimes
perturbed by 1e-4. Parameters: TolTangency 1e-6..1e-8, Epsilon 1e-5..1e-7, Deflection 0.001..0.1, Increment
0.01..0.2. The oracle runs single-threaded.

| golden | op | cases | values compared | bit-identical | worst ulps | flags + eval counts equal |
|---|---|---|---|---|---|---|
| intss_walk | PWalking (+ PutToBoundary, SeekAdditionalPoints) | 353 | 416,493 | 100% | 0 | 353 / 353 |
| intss_walk | PerformFirstPoint | 120 | 665 | 100% | 0 | 120 / 120 |
| intss_walk | Int2S Perform (with and without ChoixIso) | 171 | 1,694 | 100% | 0 | 171 / 171 |
| intss_walk | DistanceMinimizeByGradient / ByExtrema, HandleSingleSingularPoint | 258 | 860 | 100% | 0 | 258 / 258 |
| intss_walk_hard | PWalking | 212 | 195,937 | 100% | 0 | 212 / 212 |
| intss_walk_hard | PerformFirstPoint | 70 | 315 | 100% | 0 | 70 / 70 |
| intss_walk_hard | Int2S | 107 | 924 | 100% | 0 | 107 / 107 |
| intss_walk_hard | minimisers | 153 | 510 | 100% | 0 | 153 / 153 |

617,398 doubles in all. In the main golden 271 of 353 walks are done (269 with more than 4 points, up to 615 points;
8 closed, 7 tangent at the first point, 4 at the last), SeekAdditionalPoints adds points on 90 lines; Int2S covers
empty, tangent and regular results for every ChoixIso.

## Not ported

- IntImp_IntCS / IntImp_ZerCSParFunc (curve/surface): PWalking and PrmPrm do not use them; only
  IntPatch_CurvIntSurf does.
- The debug output under `#ifdef OCCT_DEBUG`.

## Follow-ups

- Add the occt-extrema2 dependency and drop `pwalking_extrema.rs`.
- PutToBoundary moves a point in only 3 + 4 cases of the goldens; a family of walks that end near a boundary would
  cover SeekPointOnBoundary more strongly.
