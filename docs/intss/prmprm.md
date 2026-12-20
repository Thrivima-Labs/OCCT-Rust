# IntPatch_PrmPrmIntersection, IntPatch_RstInt, IntPatch_WLineTool: parametric/parametric intersection

`crates/occt-intss/src/intpatch/prmprm.rs` ports IntPatch_PrmPrmIntersection (OCCT 8.0.2,
`ModelingAlgorithms/TKGeomAlgo/IntPatch`): it takes start points from IntPolyh (or a grid of samples, or a list,
or one point), marches each with IntWalk_PWalking, turns the walked lines into IntPatch_WLine, puts the vertices
on the domain restrictions with IntPatch_RstInt and keeps the lines apart. `wline_tool.rs` ports
IntPatch_WLineTool, the post-processing IntPatch_Intersection applies to those lines.

## Ported files and Rust modules

| OCCT | Rust |
|---|---|
| IntPatch_PrmPrmIntersection.cxx/.lxx: Perform (ClearFlag with IntPolyh, its PointDepart grid branch over 2500 samples, list of points, one start point), PointDepart, NewLine, Remplit/RemplitLin/RemplitTri, Grille/Code/Dans helpers, the file statics (IsPointOnLine, AddWLine, MakeNewPoint, SeveralWlinesProcessing, DublicateOfLinesProcessing, AdjustOnPeriodic), accessors | `intpatch/prmprm.rs`: `PrmPrmIntersection` |
| IntPatch_PrmPrmIntersection_T3Bits | `prmprm.rs`: private `T3Bits` |
| IntPatch_InfoPD (the PointDepart tables) | `prmprm.rs`: private `InfoPD` |
| IntPatch_RstInt.cxx (PutVertexOnLine and its statics Recadre, Tol3d, CoincideOnArc, VerifyTgline, GetLinePoint2d, FindParameter) | `intpatch/rst_int/mod.rs`: `put_vertex_on_line` |
| IntPatch_CSFunction, IntPatch_CurvIntSurf (IntImp_IntCS instance) | `rst_int/curv_int_surf.rs` (private) |
| Intf_InterferencePolygon2d, Intf_SectionPoint, Intf_TangentZone over IntPatch_Polygo | `rst_int/intf.rs` (private copy, see below) |
| IntPatch_WLineTool.cxx: ComputePurgedWLine, JoinWLines, ExtendTwoWLines and every static helper (MakeNewWLine, MovePoint, DeleteOuterPoints, IsInsideIn2d/3d, DeleteByTube, IsSeamOrBound, IsIntersectionPoint, ExtendTwoWLFirstFirst/FirstLast/LastFirst/LastLast, CheckArgumentsToExtend, CheckArgumentsToJoin, CheckArgumentsToFill, ExtendFirst/ExtendLast, FillPointsHash, ...) | `intpatch/wline_tool.rs` |

## Public API

```rust
use occt_intss::intpatch::prmprm::PrmPrmIntersection;
let mut pp = PrmPrmIntersection::new();
pp.perform(&s1, &mut d1, &s2, &mut d2, tol_tangency, epsilon, deflection, increment, clear_flag)?;
pp.perform_list(&s1, &mut d1, &s2, &mut d2, tt, eps, defl, incr, &mut list_of_pnts)?;   // appends the closed images
pp.perform_start(&s1, &mut d1, &s2, &mut d2, u1, v1, u2, v2, tt, eps, defl, incr)?;
pp.is_done(); pp.is_empty()?; pp.nb_lines()?; pp.line(n)?; pp.lines();
pp.new_line(&s1, &s2, num, low, high, nb_insert)?;

use occt_intss::intpatch::rst_int::put_vertex_on_line;
put_vertex_on_line(&mut line, &surf, &mut domain, &other_surf, on_first, tol)?;

use occt_intss::intpatch::wline_tool::{compute_purged_wline, join_wlines, extend_two_wlines, MAX_CONCAT_ANGLE};
compute_purged_wline(&wline, &s1, &s2, &d1, &d2)? -> Option<WLine>;   // None = OCCT's null handle
join_wlines(&mut lines, &mut points, &s1, &s2, tol3d)?;                // cylinder/cylinder only, as OCCT's caller
extend_two_wlines(&mut lines, &s1, &s2, tol3d, &periods, &box1, &box2, &critical_points)?;
```

Not ported: the Perform overloads that take an IntPatch_Polyhedron (and IntPatch_Polyhedron itself,
`intpatch/polyhedron.rs` stays a stub); IntPatch_Intersection does not call them in OCCT 8.0.2.

## Design notes

- Handle sharing. `new IntPatch_WLine(PW.Line(), ...)` shares the PWalking line; OCCT reads `PW.Line()->Value(..)`
  after RstInt has inserted points into the WLine (they are the same object). The port clones the walked line into
  the WLine and reads the WLine's points where OCCT reads `PW.Line()` after the insertion, so the values are the
  same. ComputePurgedWLine likewise shares one IntSurf_LineOn2S between successive WLines; the port keeps one
  `LineOn2S` and a vertex list and builds the WLine at the end.
- ExtendTwoWLines works on IntPatch_WLine handles whose LineOn2S grows at the front while indices taken before stay
  in use; the port keeps the original indices and returns, from each ExtendTwoWL*, how many points it put in front
  (the shift), so every later access lands on the same point as OCCT's.
- The do/while of the ClearFlag Perform, with its `continue`s, is a labelled block; the loop condition, the
  `ver--`/`++ver` index dance and the per-section transition rule (`>= 0` in the first section and the list variant,
  `> 0` in the tangent zones, the grid branch and the start-point variant) are kept as written.
- `EnablePurging(!hasBeenAdded)` only in the first section and the tangent zones, as in OCCT (`LineRules`).
- PointDepart: 200 x 200 grid, 15 x the samples, T3Bits of 128^3 bits; the `(int)` casts go through the x86
  truncation (`real_to_int_x86`); u3/v3 are not reset between the S1 and S2 nearest searches, AdjustOnPeriodic's
  bModified is not reset per k: both as OCCT.

## Bit-identity

Bit-identical on every golden: every line, vertex, WLine point, transition, arc index and parameter, IsDone /
IsEmpty, the topol tools' sample counts after Perform, the ComputePurgedWLine / JoinWLines / ExtendTwoWLines results
and the list-of-points output, 0 ulps. No case needed the tolerance comparison (the test still measures one if a
line ever differs: `compare_line_tol`, reported as the max vertex / point distance).

## Exceptions vs release OCCT

No golden case throws (the oracle records `"e":1` per Perform / tool call; none in the goldens). Places where release
OCCT (No_Exception) reads out of range or a null handle return `Err` in the port:

- `IntPatch_WLine::Vertex(i)` out of range and FillPointsHash's vertex index (WLineTool): `Error::OutOfRange`.
- SeveralWlinesProcessing reading `VPold.Value(2)` with one vertex: `Error::OutOfRange`.
- TabPtDep out of range in the tangent-zone section, NewLine's index past High: `Error::OutOfRange`.
- PointDepart on a topol tool without sample parameters (null handle) or undefined ones: `Error::Failure`.
- `NewLine` / a line that is not a WLine where OCCT down-casts: `Error::TypeMismatch`.
- RstInt on a null vertex handle or a line that is neither WLine nor RLine: `Error::Domain` (as OCCT's DomainError).
- IsEmpty / NbLines / Line before a successful Perform: `Error::NotDone` (OCCT's StdFail_NotDone).

## Quirks kept

- RstInt Recadre: the lower V test of a torus on surface 2 compares with V1p (OCCT's typo).
- Bnd_Range::IsIntersected is used as a bool (In or Boundary counts) in the mid-point loop of IsSeamOrBound and in
  CheckArgumentsToExtend, and compared with `== IntersectStatus_In` elsewhere, as OCCT.
- Release gp: gp_Dir of a null vector gives NaN instead of throwing and gp_Vec::Angle of it NaN (all comparisons
  false); `release_dir` / `release_angle` in wline_tool.rs reproduce it.
- The CSFunction point is the midpoint of the surface and curve points, computed as `(a + b) / 2` on XYZ.

## OCCT UB excluded from the goldens

None was needed: the ASan run (below) of all eight goldens is clean. The UB paths listed under Exceptions are not
reached by any golden case.

## Private helpers

- `rst_int/intf.rs`: a copy of occt-int2d's `poly_poly.rs` (Intf_InterferencePolygon2d, SectionPoint, TangentZone)
  adapted to `intpatch::poly::Polygon2d` (IntPatch_PolyLine / PolyArc), plus `nb_section_points`, `pnt_value`,
  `param_on_first/second`. occt-int2d's version is tied to its own polygon trait; follow-up: let it take a generic
  polygon and drop the copy.
- `rst_int/curv_int_surf.rs`: IntPatch_CSFunction + IntImp_IntCS (FunctionSetRoot, 100 iterations, three starts).

## Tests and agreement

Oracle `oracle/intss_prmprm.cpp` (`make -C oracle bin/intss_prmprm`; `bin/intss_prmprm <part>` writes the golden of
that part, OMP_NUM_THREADS=1; `make goldens` only writes part 0). Test `crates/occt-intss/tests/intss_prmprm.rs`.
ASan: `oracle/intss_prmprm_asan.sh` (PrmPrm, RstInt, CSFunction, CurvIntSurf, WLineTool, SpecialPoints, PolyLine,
PolyArc, Polygo, Intf_InterferencePolygon2d, PWalking, TheInt2S, IntPolyh, math_FunctionSetRoot compiled with
-fsanitize=address -DNo_Exception): all eight parts ASan clean and output = golden.

| Golden (part) | Cases | What | Lines | Tool checks | Values compared | Agreement |
|---|---|---|---|---|---|---|
| intss_prmprm (0) | 64 | bsp x bsp, bez x bez, bsp x bez, patch x quadric, nearly tangent, periodic tube x patch (seam), apex/pole, none | 88 | 88 purge | 156,644 | 100% exact, 0 ulps |
| intss_prmprm_b (4) | 64 | part 0, other seed | 88 | 88 purge | 145,431 | 100% exact |
| intss_prmprm_q (1) | 42 | quadrics walked as parametric: cyl/cyl (equal radii, skew), cone/cone small angle, sphere/cyl, torus, cone apex | 87 | 87 purge, 14 join, 42 extend | 333,188 | 100% exact |
| intss_prmprm_q2 (5) | 42 | part 1, other seed | 87 | 87 purge, 14 join, 42 extend | 294,000 | 100% exact |
| intss_prmprm_lst (2) | 64 | list of points (IntPolyh points, some snapped to closed bounds) then ClearFlag=false Perform; start-point Perform | 103 | | 121,973 | 100% exact |
| intss_prmprm_grid (3) | 8 | PointDepart branch (28..37 x 28..41 pole B-splines, up to 109 samples) | 12 | 12 purge | 21,962 | 100% exact |
| intss_prmprm_wlt (6) | 54 | JoinWLines (59 throws as OCCT on non-cylinders, 34 joins) and ExtendTwoWLines (92) on two pieces cut from a walked line, gaps 1..3 points, second piece reversed or not | | 185 | | 100% exact |
| intss_prmprm_tz (7) | 42 | tangent configurations: planes turned by 1e-7..1e-3, coincident patches, Bezier cap on a sphere, cylinder/plane, torus/plane, inner spheres, planes crossing on IntPolyh nodes (1..20 tangent-zone points) | 21 | 21 purge | | 100% exact |

Purge changed 56 of the lines (fewer points), ExtendTwoWLines changed lines in 2 cases, the list variant appended
closed images in 2 cases. A mutation check (midpoint of CSFunction, the purge ratio and MAX_CONCAT_ANGLE altered)
failed all seven tests that existed then (before intss_prmprm_tz).

Not reached by any golden (seen with temporary counters): the tangent-zone section making a new line (all its points
were already on lines), DublicateOfLinesProcessing, AddWLine's removal of an earlier line.

## Not ported

- The IntPatch_Polyhedron Perform overloads and IntPatch_Polyhedron (`intpatch/polyhedron.rs` stub).

## Follow-ups

- Cases that reach the tangent-zone new-line branch, DublicateOfLinesProcessing and AddWLine's removal.
- occt-int2d: a polygon-generic Intf_InterferencePolygon2d so `rst_int/intf.rs` can go.
- `make goldens` writes only part 0 of intss_prmprm; parts 1..7 need `bin/intss_prmprm <part>` (a Makefile rule
  per part would fix it; the Makefile is shared, not changed here).
