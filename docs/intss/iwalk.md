# IntWalk_IWalking and IntPatch_ImpPrmIntersection: implicit/parametric intersection

Card T6a, milestone 4 of `crates/occt-intss`. The walk along the intersection of an implicit surface (plane,
cylinder, sphere, cone) with a parametric one, and the intersection algorithm built on it.

## Ported files and Rust modules

| OCCT 8.0.2 | Rust |
|---|---|
| IntWalk/IntWalk_IWalking.gxx, .lxx (as IntPatch_TheIWalking_0.cxx) | `src/intwalk/iwalking.rs` (struct, Perform x2, Cadrage, TestArretPassage x2, TestArretAjout, TestArretCadre, TestDeflection, FillPntsInHoles, MakeWalkingPoint, OpenLine, AddPointInCurrentLine, IsValidEndPoint, RemoveTwoEndPoints, IsPointOnLine x2, IsTangentExtCheck, accessors) |
| IntWalk_IWalking_3.gxx part (ComputeOpenLine, TestPassedSolutionWithNegativeState) | `src/intwalk/iwalking_open.rs` |
| IntWalk_IWalking_4.gxx part (ComputeCloseLine) | `src/intwalk/iwalking_close.rs` |
| IntWalk_IWLine.gxx / IntPatch_TheIWLineOfTheIWalking | `src/intwalk/iwalking_line.rs` (`IWLine`) |
| IntPatch_TheIWalking, IntPatch_TheIWLineOfTheIWalking (instantiation) | `src/intpatch/iwalking.rs` (type aliases) |
| IntPatch_ImpPrmIntersection.cxx/.hxx/.lxx: Perform, ComputeTangency, Recadre, GetLocalStep, IsCoincide, CheckSegmSegm, accessors, SetStartPoint | `src/intpatch/impprm/mod.rs` |
| same file: DecomposeResult, IsSeamOrPole, AdjustUFirst, GetVertices, SearchVertices, IsSeamParameter, AdjustU, Correct2DBounds, AdjustLine, InsertSeamVertices, ToSmooth, TestMiddleOnPrm, VerifyVertices, AddVertices, PutIntVertices, HasInternals, MakeSplitWLine, SplitOnSegments, IsPointOnBoundary, DetectOfBoundaryAchievement | `src/intpatch/impprm/decompose.rs` |
| TopTrans_CurveTransition (used by ComputeTangency) | `src/intpatch/impprm/top_trans.rs`: private copy of occt-classify's port |

## Public API

- `intwalk::iwalking::IWalking::new(epsilon, deflection, step, to_fill_holes)`, `perform(&[PathPoint],
  &[InteriorPoint], &mut F, &Surface, reversed)`, `perform_open(&[PathPoint], &mut F, &Surface, reversed)`,
  `is_done`, `nb_lines`, `value(i)` (`&IWLine`), `lines_mut`, `nb_single_pnts`, `single_pnt(i)`; NotDone as `Err`.
- `IWFunction<'a>` (the TheIWFunction interface), implemented by `SurfFunction` (IntPatch_TheSurfFunction) and by
  `CountingFunction<F>` (counts Value/Derivatives/Values; used by the test to compare evaluation counts).
- `IWLine`: `nb_points`, `value(i)`, `line`, `is_closed`, `has_first_point`/`has_last_point`,
  `first_point_index`/`last_point_index` (`Err(Domain)` when absent), `first_point`/`last_point`,
  `nb_passing_point`, `passing_point(i)`, `tangent_vector()` ((vector, index)), `is_tangent_at_begining/end`,
  `take_line` (for ImpPrm, which takes the LineOn2S over).
- `intpatch::impprm::ImpPrmIntersection::new()`, `with(...)`, `set_start_point(u, v)`, `perform(s1, &mut d1, s2,
  &mut d2, tol_arc, tol_tang, fleche, pas)`, `is_done`, `is_empty`, `nb_lines`, `line(i)`, `lines()`, `nb_pnts`,
  `point(i)`; StdFail_NotDone as `Err(NotDone)`.

## Design notes

- The walk is generic over `IWFunction` (OCCT's generic argument). `TheIWFunction aFuncForDuplicate = Func;` (a
  slicing copy used with the shared solver in IsPointOnLine) is `IWFunction::duplicate`, whose type is the base
  `SurfFunction` even for the counting wrapper, as the slice is in OCCT; it rebuilds the function from quadric,
  surface and tolerance, which is equivalent because every use starts with a Value call.
- The walking data (`wd1`, `wd2`, `nbMultiplicities`) keep OCCT's dummy entry at index 0 so the 1-based indices
  read the same.
- ImpPrm builds each WLine from the IWLine's LineOn2S (taken over, as the handle is shared in OCCT); Recadre reads
  the points back from the WLine's curve, which is the same object.
- DecomposeResult works on a copy of the line's points and writes the adjusted points (AdjustLine,
  InsertSeamVertices) back into the line right away: in OCCT they modify the line's own LineOn2S through the shared
  handle, so the change shows whether or not the line is decomposed (a restriction line that is not decomposed is
  appended with its adjusted points; when no line is decomposed `slin` keeps the adjusted lines).
- Lines are `Line::W` / `Line::R`; the vertex junction loops and the segment treatment work on the enum.

## Bit identity

Every compared value is bit-identical (tables below). The ported code has no trigonometric calls of its own (only
`PI` arithmetic); the sphere pole points go through occt-gp's `elslib::value_sphere` (verified there).

## Exceptions vs release OCCT

Release OCCT is built with No_Exception (Raise_if compiled out):
- gp_Vec::Normalized (TestDeflection) and gp_Dir(gp_Vec) (ComputeTangency, the transitions) have no zero check:
  the port divides the same way (`normalized_nc`, `dir_nc`, the latter with gp_Dir's unit fast path).
- Explicit throws kept as `Err`: Standard_ConstructionError when neither surface is a quadric (ImpPrm Perform) and in
  MakeWalkingPoint for a bad case; the inline throws of IntPatch_TheSurfFunction::Direction3d/2d at a tangent point;
  StdFail_NotDone of the accessors; Standard_DomainError of RLine::NbPnts without polygon; Standard_TypeMismatch of
  AddSingularPole. The golden has 11 ConstructionError cases, all agreed.

## Faithful quirks kept

- Perform's U re-framing of the line points tests `typeS1` (the parametric surface) for U when reversed, and
  `typeS2` for V in both directions.
- The restriction-removal loop takes the U resolution with the V period (and V with U) of the other surface as in
  OCCT; it stops at the first walking line or non-iso restriction (`break`, not `continue`).
- `anArc->Trim(aFPar, aLPar, theArcTol)` in DecomposeResult discards its result: no-op.
- ComputeTangency reuses one IntSurf_PathPoint across the points: its passing and tangency flags and directions
  carry over until set again (`SetValue` resets only the point and the parameter list).
- `mySRangeU/V` are never reset by Clear (as OCCT); `seqAlone` and `seqSingle` are not cleared either.
- RemoveTwoEndPoints' `seqAlone.Remove(iseq--)` examines the element that slides into the slot.

## OCCT UB

- The 2-argument Perform (no interior points) does not call Clear: on a fresh walker the 1-based reads of the
  walking data run one past the end. `perform_open` restarts the data with the dummy entry (as Clear does) and is
  not in the golden (ImpPrm never calls it).
- PointLineLine(IndOfPoint) on an unbound key throws NoSuchObject (never reached on OCCT's paths); the port returns
  false.
- DecomposeResult on a restriction line without polygon dereferences a null curve; such lines cannot reach it
  (RLine::NbPnts throws first in Perform), the port returns `Err(Failure)`.

ASan (oracle/intss_iwalk_asan.sh, IWalking, ImpPrm, RstInt, SpecialPoints, the lines, the start point searches,
math_FunctionSetRoot, TopTrans compiled with -fsanitize=address): both oracles clean, outputs equal to the goldens.

## Private helpers that belong elsewhere

- `impprm/top_trans.rs`: copy of occt-classify `top_trans.rs` (occt-intss does not depend on occt-classify).
- `dir_nc` (gp_Dir(gp_Vec) without check, unit fast path) duplicates occt-gp's `Dir::new_nc`, which is
  `pub(crate)`.

## Tests and agreement

| Test | Golden | Cases | Values compared | Bit-identical | Worst |
|---|---|---|---|---|---|
| tests/intss_iwalk.rs | goldens/intss_iwalk.json (oracle/intss_iwalk.cpp) | 400 (831 lines) | 177,427 | 100% | 0 ulps |
| tests/intss_iwalk_imp.rs | goldens/intss_iwalk_imp.json (oracle/intss_iwalk_imp.cpp) | 550 (1,001 lines compared, 11 throws) | 302,003 | 100% | 0 ulps |

- IWalking oracle: IntPatch_TheIWalking run directly with a subclass of IntPatch_TheSurfFunction counting its
  Value/Derivatives/Values calls; path points from IntPatch_TheSOnBounds through ImpPrm's ComputeTangency (copied
  verbatim into oracle/intss_iwalk_common.hxx, it is file-static), interior points from IntPatch_TheSearchInside;
  the inputs are written out and fed to the port. Compared: every line point (3D + both UV), closed flag, first/last
  path point indices, passing points, tangent vector and index, tangency at both ends, single points; evaluation
  counts equal in all 400 cases. Mixed: reversed flag, ToFillHoles on/off, 3 deflections, 3 steps.
- ImpPrm oracle: pairs built around a point of the parametric surface (torus, Bezier, B-spline, extrusion,
  revolution, offset, trimmed B-spline): tangent and near-tangent (1e-7, 1e-3) planes, spheres and cylinders,
  cones with their apex on the surface, arbitrary planes/cylinders/cones through the point, and planes, cylinders and
  spheres through a restriction (restriction segments: 81 RLines in the golden). Quadric first or second, 3 steps, one case in
  ten with SetStartPoint, one in fifty with no quadric. Compared: IsDone, IsEmpty, NbPnts, every line in full
  (type, transitions, situations, iso flags, vertices with point, parameters, tolerance, tangency, multiplicity,
  arcs by index, transitions on the arcs, vertices on the domains, all points).
- Not compared: 27 cases (all cones/spheres against extrusions or revolutions) where the port stops with
  `NotImplemented("Extrema_ExtPExtS"/"Extrema_ExtPRevS")`: IntPatch_SpecialPoints projects points on the
  parametric surface with Extrema_ExtPS, whose extrusion/revolution branches are not ported in occt-extrema. One
  tangent-cylinder case (23 MB of output) is left out of the golden for size; it was bit-identical too when run.

## Not ported

Nothing of the two files. The IntPatch_ImpPrmIntersection constructor with arguments is `with(...)`.

## Follow-ups

- occt-extrema: Extrema_ExtPExtS and Extrema_ExtPRevS (unblocks the 27 cases).
- Move TopTrans_CurveTransition to a crate both occt-classify and occt-intss use; make `Dir::new_nc` public in
  occt-gp.
- `perform_open` (2-argument Perform) has no oracle (UB in OCCT on a fresh walker).
