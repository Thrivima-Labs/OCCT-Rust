# occt-intss: surface/surface intersection without approximation (card T6a)

Port of OCCT 8.0.2 `ModelingAlgorithms/TKGeomAlgo/{IntSurf, IntPatch, IntImp, IntWalk, IntPolyh, IntStart}` plus the
Adaptor3d pieces they need (Adaptor3d_HVertex, Adaptor3d_TopolTool, Adaptor3d_HSurfaceTool). This is every
surface/surface intersection path in `IntPatch_Intersection` that does not approximate lines:

- quadric/quadric (`ImpImpIntersection`, all 15 pairs);
- implicit/parametric (`ImpPrmIntersection` with `IWalking`);
- parametric/parametric (`PrmPrmIntersection` with `IntPolyh` start points and `PWalking`);
- line purging and joining (`WLineTool`);
- the dispatcher.

GeomInt, ApproxInt and GeomAPI_IntSS are card T6b. No branch in this crate reaches them.

**Headline:** 7,276,855 values compared with OCCT 8.0.2, **100% bit-identical, worst 0 ulps**, with 1,868 OCCT
exceptions agreed. No case needed the tolerance fallback: every compared walk follows OCCT's steps exactly.

- Discrete results are equal in every compared case: line counts and types, vertex flags, arcs, transitions, the
  IsDone / IsEmpty / TangentFaces / OppositeFaces flags, and step and evaluation counts where they are recorded.
- In the end-to-end `IntPatch_Intersection` goldens, all 2,071 cases are compared and agree on line count and type, except 36 pending on code
  outside this crate (see "Not ported"). Those cases cover 11.2 M walking-line points, all hashed bit for bit.
- 40 tests pass (`cargo test --release -p occt-intss`, about 55 s). `cargo clippy -p occt-intss --all-targets`
  is clean. Every oracle is ASan-clean.

The work was split by topic. Each topic has a detailed report in `docs/intss/`, following the porting guide's §9
template:

| topic | report | OCCT classes |
|---|---|---|
| tools | [intss/tools.md](intss/tools.md) | IntSurf (Quadric, QuadricTool, PathPoint, InteriorPoint, Couple, MakeTransition, SetPeriod), Adaptor3d_HSurfaceTool, Adaptor3d_TopolTool, IntPatch_HInterTool, HCurve2dTool, ArcFunction, TheSurfFunction (IntImp_ZerImpFunc), IntStart_SearchOnBoundaries (TheSOnBounds), IntStart_SearchInside (TheSearchInside) |
| model | [intss/model.md](intss/model.md) | IntSurf_PntOn2S/LineOn2S/Transition, IntPatch_Point, Line/PointLine, GLine, ALine, RLine, WLine (all ComputeVertexParameters), Polygo/PolyLine/PolyArc, SpecialPoints, ALineToWLine; the shared oracle dumper and Rust line comparer |
| walk | [intss/walk.md](intss/walk.md) | IntImp (ConstIsoparametric, ComputeTangence, ZerParFunc, Int2S), IntWalk_PWalking (all of it) |
| polyh | [intss/polyh.md](intss/polyh.md) | the whole IntPolyh package |
| impimp | [intss/impimp.md](intss/impimp.md) | IntPatch_ImpImpIntersection (all quadric pairs, cyl/cyl WLine machinery, restrictions, RLines, tangent zones) |
| iwalk | [intss/iwalk.md](intss/iwalk.md) | IntWalk_IWalking (IntPatch_TheIWalking, TheIWLine), IntPatch_ImpPrmIntersection |
| prmprm | [intss/prmprm.md](intss/prmprm.md) | IntPatch_RstInt (with CSFunction/CurvIntSurf), IntPatch_WLineTool, IntPatch_PrmPrmIntersection (IntPolyh-based overloads) |
| inter | [intss/inter.md](intss/inter.md) | IntPatch_Intersection (all Perform overloads, TreatAsBiParametric, the FUN_* infinite-surface helpers, CheckSingularPoints, DefineUVMaxStep, PrepareSurfaces), benchmark |

## Design notes

- **Surfaces and domains.** Adaptor3d_Surface is occt-brepadaptor's `SurfaceAdaptor`.
  - Domain arcs are `HCurve2d = Arc<Curve2dAdaptor>` and vertices are `Arc<HVertex>`. OCCT's handle-identity tests
    become `Arc::ptr_eq`.
  - `TopolTool` creates its arcs once, so identity is stable. Oracles name an arc by its index in the TopolTool's
    order.
- **Lines.** OCCT's polymorphic `Handle(IntPatch_Line)` becomes `enum Line { G, A, R, W }`, which derefs to the
  shared `LineBase`. OCCT's down-casts become `as_gline()` / `as_wline_mut()` and so on.
  - `LineOn2S` is owned. OCCT shares the handle, but no ported path mutates it through two owners.
- **Generic code.** The `.gxx` templates (IntWalk_IWalking, IntStart_*, IntImp_*) are ported once for the types
  IntPatch instantiates them with. The walk takes its function through a trait (`IWFunction`).
- **IntPolyh.** OCCT finds triangle pairs with a BVH. The port uses an exact X-sweep sorted by (i, j), which gives
  the same pairs in the same order (see polyh.md).
- **Evaluation counts.** `intimp/eval.rs` keeps thread-local Value/D1/D2 counters, so the tests can compare
  evaluation counts with OCCT's.

## How bit-identity is kept

- OCCT's operation order, branches and stopping tests are kept throughout.
- glibc `sincos` is used where OCCT's binary calls it.
- `std::min` / `std::max` NaN semantics are kept.
- INT_MAX wrap-around in the SearchOnBoundaries tangent scan is kept.
- OCCT's stale-reuse behaviour of IntPolyh_Array is kept.
- Variables OCCT reuses across loop iterations keep the same scope.

Each report lists its quirks. Examples:

- IntCyCo takes its U2,V2 from Quad1.
- IntCoTo never sets bEmpty.
- `mB <= -mB - 1` in BoundariesComputing.
- FUN_NewFirstLast's missing `else`.
- The double purge in the dispatcher.
- IntPatch_Intersection's tolerance clamp is overwritten.

## Exceptions and the release build

OCCT throws become `Err(Error::…)` under the same conditions; 1,868 throws are agreed across the goldens.

| source | throws agreed |
|---|---:|
| tools | 702 (456 Quadric/transition queries that give NaN in release OCCT and are recorded explicitly, 246 surface queries) |
| model | 1,094 (inline accessor range checks) |
| prmprm | 59 (JoinWLines on non-cylinder pairs) |
| iwalk | 11 (Standard_ConstructionError) |
| impimp | 1 |
| inter | 1 |

Where release OCCT reads out of range or dereferences a null handle, the port returns `Err` and those inputs are kept
out of the goldens. Each report lists them.

## OCCT undefined behaviour excluded from the goldens

ASan scripts (`oracle/intss_*_asan.sh`) compile the OCCT sources that do the work into the oracles with
`-fsanitize=address`. All oracles are clean, and their ASan outputs equal the goldens.

Inputs kept out on purpose:

- Out-of-range FirstPoint/LastPoint reads on lines (model).
- The 2-argument IWalking Perform, which skips Clear and reads past its arrays. The port adds the missing entry;
  ImpPrm never calls it.
- BSplSamplePnts with minimum sample counts of 4 or less.
- Degenerate frames, which the oracles now skip explicitly so that builds with and without No_Exception produce the
  same cases.
- Excluded for size or time, not UB:
  - two ImpImp pairs where OCCT spends 20 s and 119 s in TheSOnBounds on unbounded arcs;
  - one ImpPrm tangent-cylinder case whose output is 23 MB (bit-identical when run).

## Private helpers that belong in other crates (follow-ups)

- **occt-math:**
  - math_FunctionSample and FunctionAllRoots with state numbers (`intstart/all_roots.rs`);
  - `brent` (impimp).
- **occt-extrema:**
  - Extrema_EPCOfExtPC2d (`intpatch/hinter_tool.rs`);
  - the conic ExtPC glue (impimp);
  - Extrema_GenLocateExtPS + FuncPSNorm copies (`intwalk/pwalking_extrema.rs`, `intpatch/special_points.rs`): now that occt-intss
    depends on occt-extrema2, these can switch to it once occt-extrema2 is verified.
- **occt-extrema2's GeomGridEval:** `intpolyh/grid_eval.rs` is a private copy.
- **An IntCurveSurface crate:** the conic/quadric part of IntCurveSurface_HInter (`intstart/search_on_boundaries.rs`).
- **occt-int2d:** `intpatch/rst_int/intf.rs`, a polygon-generic copy of occt-int2d's poly/poly interference.
- **occt-classify:** TopTrans_CurveTransition (`intpatch/impprm/top_trans.rs`).
- **occt-gp:** public `Dir::new_nc`.
- **occt-geom:** `get_iso` (inter).

## Tests and agreement

| golden(s) | what | cases | values compared | bit-identical | worst | throws agreed |
|---|---|---:|---:|---:|---:|---:|
| intss_tools_{quad,surf,arc,sob,inside} | Quadric, MakeTransition, HSurfaceTool, TopolTool, HInterTool, ArcFunction, TheSOnBounds (2,772 points, 493 segments), TheSearchInside (18,387 points) | 6,580 | 1,291,140 | 100% | 0 | 702 |
| intss_model, intss_model_{pl,sp,a2w} | Point, GLine, ALine, RLine, WLine, curvature radius, PolyLine, PolyArc, SpecialPoints, ALineToWLine (1,519 walking lines, 932,389 points) | 12,900 | 1,012,376 | 100% | 0 | 1,094 |
| intss_walk, intss_walk_hard | PWalking (565 walks, up to 615 points), PerformFirstPoint, Int2S, minimisers; flags and evaluation counts equal | 1,444 | 617,398 | 100% | 0 | 0 |
| intss_polyh, intss_polyh_mail | IntPolyh_Intersection (both constructors), full meshing pipeline state | 190 pairs, 760 ops | 679,468 | 100% | 0 | 0 |
| intss_impimp, _ct, _cycy, _cycy2 | ImpImpIntersection on every quadric pair: 4,551 lines (219 RLines), 13,273 vertices, 124,834 WLine points, 158 TangentFaces | 3,901 pairs | 1,048,652 | 100% | 0 | 1 |
| intss_iwalk | IWalking run directly (831 lines; evaluation counts equal) | 400 | 177,427 | 100% | 0 | 0 |
| intss_iwalk_imp | ImpPrmIntersection (1,105 lines, 81 RLines) | 550 | 326,535 | 100% | 0 | 11 |
| intss_prmprm, _b, _q, _q2, _lst, _grid, _wlt, _tz | PrmPrmIntersection (IntPolyh and start-point variants), WLineTool purge/join/extend, RstInt, tangent zones | 380 | 1,275,601 | 100% | 0 | 59 |
| intss_inter_{gg,inf,gp,pp,aux} | IntPatch_Intersection end to end: GeomGeom 592, GeomParam 494, ParamParam 606, collinear 20, self 17 cases | 2,071 | 848,258 | 100% | 0 | 1 |
| **total** | | | **7,276,855** | **100%** | **0** | **1,868** |

- Line count and type agree in every compared case.
- Where bit-identity breaks: nowhere among the compared values. The tolerance-mode comparer in
  `tests/common/mod.rs` exists but is never needed.
- The tests detect real changes:
  - Dividing PWalking's deflection estimate by 8.0001 instead of 8 makes 91 of 353 walks differ.
  - A deliberate mutation in PrmPrm fails all 7 PrmPrm tests that existed at the time.

### Regenerating the goldens

Some oracles take a part argument (`intss_impimp`, `intss_prmprm`, `intss_inter`, `intss_model*`). `make goldens`
writes only their default part. The command for each part is in its topic report.

Two goldens are slightly over 10 MB: `intss_model_a2w.json` (10.1 MB) and `intss_model_pl.json` (10.3 MB). In
total, the 33 goldens take 196 MB.

## Benchmarks

`oracle/intss_bench.cpp` and `cargo run --release -p occt-intss --example bench` use the same splitmix64 inputs,
one thread, best of 5. The checksums are equal on all 12 rows. Measured 2026-12-19 on a shared machine, so
differences under about 10% are noise.

| op | OCCT ns | Rust ns | OCCT/Rust |
|---|---:|---:|---:|
| ImpImp sphere/plane | 27,692 | 20,416 | 1.36 |
| ImpImp cyl/cyl (WLine) | 852,999 | 882,529 | 0.97 |
| ImpImp cone/sphere | 18,054 | 13,148 | 1.37 |
| PWalking sphere/plane | 152,678 | 167,035 | 0.91 |
| IntPolyh bezier/bezier | 364,164 | 173,907 | 2.09 |
| PrmPrm bezier/bezier | 1,325,364 | 1,383,616 | 0.96 |
| ImpPrm plane/bezier | 274,196 | 322,758 | 0.85 |
| Intersection sphere/plane | 28,033 | 21,139 | 1.33 |
| Intersection cyl/cyl | 882,506 | 963,456 | 0.92 |
| Intersection cone/sphere | 18,456 | 13,386 | 1.38 |
| Intersection plane/bezier | 286,113 | 324,068 | 0.88 |
| Intersection bezier/bezier | 1,362,486 | 1,378,747 | 0.99 |

The analytic paths and IntPolyh are faster than OCCT. The walking paths are 0.85–0.99x, untuned; time goes to
surface evaluation through the adaptor enum.

## Not ported

- **Dump methods and OCCT_DEBUG output.**
- **The IntPatch_Polyhedron-based PrmPrmIntersection overloads.** These are IntPatch_Polyhedron, PolyhedronTool,
  InterferencePolyhedron, PolyhedronBVH and BVHTraversal. IntPatch_Intersection uses them only for
  self-intersection. `intpatch/polyhedron.rs` is a stub, and 21 inter cases are pending on it.
- **IntImp_IntCS / ZerCSParFunc as a public class.** IntPatch_CurvIntSurf's private copy lives in `rst_int`.
- **HSurfaceTool::IsSurfG1.** It returns NotImplemented and nothing here calls it.
- **TreatLC / IsRegularity.** They need a TopoDS_Edge, which Adaptor3d_TopolTool never has, so OCCT returns at once
  and so does the port.
- **Pending on other crates** (36 `IntPatch_Intersection` cases; the tests count them separately):
  - GeomGridEval_OffsetSurface, 14 cases (offset surfaces in IntPolyh sampling);
  - PrmPrm polyhedron self-intersection, 21 cases (IntPatch_Polyhedron, InterferencePolyhedron, PolyhedronBVH,
    BVHTraversal and Intf's tangent zones and section lines, about 3,600 lines of OCCT);
  - ProjLib_ProjectOnPlane::PerformApprox, 3 cases (approximation, T6b / occt-approx2).

  The extrusion branch of the self-intersection Perform is ported (`extrusion_profile_crosses_itself`): the basis
  curve projected along the extrusion onto the plane through the origin (ProjLib_ProjectOnPlane, then
  ProjLib_ProjectedCurve and ProjLib::MakePCurveOfType, from occt-extrema), and the profile's self-intersections
  through the domain-less `GInter::perform_self_whole` (`Geom2dInt_GInter(C, TolConf, Tol)`). A profile that does
  not cross itself, or is closed and meets itself once, gives no lines; the 2 golden cases on this branch now agree.
  A profile that crosses itself goes on to the PrmPrm self-intersection, which is still pending.

  The 27 ImpPrm cases and 2 inter cases that needed Extrema_ExtPExtS / ExtPRevS now run through occt-extrema2
  (commits af3a649 and the following one), and all are bit-identical.

## Gaps and follow-ups

1. **T6b**, which builds on this crate:
   - GeomInt_IntSS / GeomInt_WLApprox / ApproxInt line approximation over `intpatch::Line`
     (`Intersection::lines()`). `ALineToWLine` and `WLineTool` are ready.
   - GeomInt_LineConstructor (line trimming by the domains; IntPatch_LineConstructor is used only in Dump and is not
     ported).
   - GeomAPI_IntSS.
2. **Coverage gaps worth targeted cases.** No golden reaches:
   - three PrmPrm branches: the tangent-zone section making a new line, DublicateOfLinesProcessing, and AddWLine
     removing an earlier line;
   - PutToBoundary moving a point in more than 7 cases;
   - the IntPolyh enlarged-zone retry finding couples;
   - the ALineToWLine torus branch of IsPoleOrSeam (IntAna never produces a torus ALine).
3. **Dependency clean-up.** occt-intss now depends on occt-extrema2 (for ExtPS). Once occt-extrema2 is verified,
   drop the private GenLocateExtPS and GeomGridEval copies; the offset-surface grid is needed there first.
   Cargo.lock's new occt-extrema2 edge is left uncommitted for the coordinator, together with the other agents' lock
   changes.
4. **Speed.** The walking paths run 0.85–0.99x OCCT's speed. Try `#[inline]` on the SurfaceAdaptor evaluators, and LTO.
5. **The private helpers above** should move to their crates.
