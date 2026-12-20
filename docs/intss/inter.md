# IntPatch_Intersection (the surface/surface dispatcher)

OCCT 8.0.2's `IntPatch_Intersection.hxx/.lxx/.cxx` (2,477 lines), all ported except `Dump`. It sorts a pair of
surfaces into quadric/quadric (IntPatch_ImpImpIntersection, then IntPatch_ALineToWLine and the WLine joins and
extensions), quadric/parametric (IntPatch_ImpPrmIntersection) and parametric/parametric
(IntPatch_PrmPrmIntersection), trims infinite surfaces, finds collinear rulings of infinite planes, cylinders, cones
and extrusions, and purges the walking lines at the end.

## Ported files -> modules (`crates/occt-intss/src/intpatch/intersection/`)

| OCCT | Rust |
|---|---|
| IntPatch_Intersection: constructors, SetTolerances, the three two-surface Perform overloads and the self-intersection Perform, TreatAsBiParametric (both variants), GeomGeomPerfom, GeomParamPerfom, ParamParamPerfom, the final ComputePurgedWLine pass, accessors | `mod.rs`: `Intersection`, `Path` |
| FUN_GetMinMaxXYZPnt, FUN_TrimInfSurf, FUN_GetUiso, FUN_GetViso, FUN_PL_Intersection, FUN_NewFirstLast, FUN_TrimBothSurf, CheckSingularPoints, DefineUVMaxStep, PrepareSurfaces, splitCone | `infinite.rs` |
| The calls into IntPatch_PrmPrmIntersection (list + ClearFlag pair, start point) and IntPatch_ImpPrmIntersection (SetStartPoint + Perform) | `engines.rs` |

Public API:

```rust
use occt_intss::intpatch::intersection::{Intersection, Path};
let mut ii = Intersection::new();
let ii = Intersection::with(&s1, &mut d1, &s2, &mut d2, tol_arc, tol_tang)?;  // ctor + Perform
let ii = Intersection::with_self(&s1, &mut d1, tol_arc, tol_tang)?;
ii.set_tolerances(tol_arc, tol_tang, uv_max_step, fleche);
ii.perform(&s1, &mut d1, &s2, &mut d2, tol_arc, tol_tang, is_geom_int, keep_rline, post_wl_proc)?;
ii.perform_with_points(&s1, &mut d1, &s2, &mut d2, ta, tt, &mut list_of_pnts, is_geom_int, keep_rline, post_wl)?;
ii.perform_start(&s1, &mut d1, &s2, &mut d2, u1, v1, u2, v2, ta, tt)?;
ii.perform_self(&s1, &mut d1, ta, tt)?;
ii.is_done(); ii.is_empty()?; ii.tangent_faces()?; ii.opposite_faces()?;
ii.nb_pnts()?; ii.point(i)?; ii.nb_lines()?; ii.line(i)?; ii.sequence_of_line(); ii.points();
ii.path();   // not OCCT: which algorithm the last Perform ran (tests, statistics)
intersection::{check_singular_points, define_uv_max_step, prepare_surfaces}  // the static helpers
```

`s1`, `s2` are `crate::adaptor::Surface`; `d1`, `d2` are `TopolTool<'a>` on them. `Err` is returned exactly where
OCCT throws in release; accessors give `Err(NotDone)` / `Err(Domain)` as OCCT does.

## Design notes

- The engines are reached through `engines.rs` only, so the dispatcher reads like OCCT. `EngineOut` carries what
  IntPatch_Intersection reads back (IsDone, IsEmpty, lines, points).
- Infinite surfaces: OCCT passes the trimmed copies made by FUN_TrimBothSurf to ImpPrm together with the original
  D1/D2. ImpPrm ties a tool's lifetime to the surface it is given, so the dispatcher hands it clones of D1/D2
  (`TopolTool` now derives `Clone`, the one change outside my files). OCCT does not read D1/D2 again after that
  call, so the cursors need not come back. PrmPrm takes the originals.
- GeomGeomPerfom clones each ALine before IntPatch_ALineToWLine::MakeWLine. MakeWLine changes the ALine's vertex
  tolerances, and OCCT drops the ALine afterwards, so working on a copy gives the same result.
- ImpImp WLines get `enable_purging(false)`, as in OCCT. The final pass is ComputePurgedWLine on every other WLine.

## Bit-identity

Every value compared is bit-identical (0 ulps) on every path; table below. Long WLines are compared on every k-th
point (k = ceil(n/80)) plus the last, and every point is covered by an FNV-1a 64 hash over the bits of all
(x, y, z, u1, v1, u2, v2). So every one of the 11.2 M WLine points is checked bit for bit.

## Exceptions vs release OCCT

1 case (inf part) throws on both sides, and the port returns `Err` there. There is no explicit throw in
IntPatch_Intersection.cxx itself. The `*_Raise_if` checks are compiled out (No_Exception), as in release.

## Faithful quirks

- The constructor and SetTolerances clamp the tolerances, but Perform overwrites them with its own clamping (kept).
- FUN_NewFirstLast is missing an `else`: the result of the "both positive" branch is overwritten (kept).
- The offset-surface iso in FUN_GetUiso/FUN_GetViso trims with UTrim = true for both the U and the V iso (kept).
- The start-point Perform runs the WLine purge twice (once in the engine branch, once in the final pass).
- The WithPoints overload computes the torus bToCheck with a different formula. Its TreatAsBiParametric always
  sends both surfaces to Bezier. The plain overload maps a cone or plane to ImpPrm. Both are kept.
- The oracle has to send stdout to /dev/null: IntPolyh prints "Cote PT2PT3 nul1" there.

## OCCT UB / cases kept out

None found. ASan (`oracle/intss_inter_asan.sh`) is clean on all five parts, with outputs equal to the goldens.
It compiles IntPatch_Intersection, ImpImp, ImpPrm, PrmPrm, RstInt, WLineTool, ALineToWLine, SpecialPoints, the
line model, IntSurf, IntAna, PWalking and IntPolyh with -fsanitize=address.

## Private helpers that belong elsewhere

- `infinite::get_iso` (FUN_GetUiso/Viso) builds Geom isos and should move to occt-geom.
- `pl_intersection` builds gp lines and could use a shared gce helper.

## Tests and agreement

`oracle/intss_inter.cpp` (+ `intss_inter_common.hxx`: quadric generator shared with impimp; B-spline, Bezier,
extrusion, revolution and offset surfaces; trimmed curves as profiles). It has 5 parts:

- gg: quadric pairs, every relation mode;
- inf: infinite planes, cylinders, cones and extrusions, plus self-intersections;
- gp: a parametric surface against a quadric placed on it;
- pp: parametric pairs, start points, non-empty ListOfPnts;
- aux: CheckSingularPoints, DefineUVMaxStep, PrepareSurfaces.

Options are randomised: TolArc and TolTang, SetTolerances, isGeomInt, keep RLine, post-WL processing, and the
overload (plain, empty list, list, start point, self).

Compared: IsDone, IsEmpty, TangentFaces and OppositeFaces (including throws), every point, and for every line its
type, transitions, vertices and WLine points (as in the impimp test).

| golden | cases | throws agreed | path | cases | values | bit-identical | worst ulps |
|---|---|---|---|---|---|---|---|
| intss_inter_gg (9.1 MB) | 897 | 0 | GeomGeom / GeomParam / ParamParam | 576 / 171 / 150 | 247,155 / 108,440 / 59,198 | 100% | 0 |
| intss_inter_inf (3.0 MB) | 160 | 1 | Collinear / GeomGeom / GeomParam / ParamParam / Self | 20 / 16 / 32 / 43 / 17 | 66 / 5,120 / 14,782 / 117,800 / 0 | 100% | 0 |
| intss_inter_gp (5.4 MB) | 392 | 0 | GeomParam / ParamParam | 261 / 107 | 168,167 / 47,211 | 100% | 0 |
| intss_inter_pp (2.1 MB) | 322 | 0 | GeomParam / ParamParam | 5 / 306 | 1,703 / 74,207 | 100% | 0 |
| intss_inter_aux (0.2 MB) | 300 | 0 | helpers | 300 | 3,932 | 100% | 0 |

Per path: GeomGeom 592 cases, 252,275 values; GeomParam 469 cases, 293,092 values; ParamParam 606 cases,
298,416 values. Every case has the same line count and line types except the collinear ones, where both sides give
0 lines. In all, 847,781 values are bit-identical.

67 cases are pending because a dependency outside this class is not ported:

| Pending dependency | Cases | Where it is needed |
|---|---|---|
| Extrema_ExtPExtS | 16 | ExtPS on an extrusion, in FUN_TrimInfSurf and CheckSingularPoints |
| Extrema_ExtPRevS | 11 | same, on a surface of revolution |
| GeomGridEval_OffsetSurface | 14 | IntPolyh sampling of offset surfaces |
| IntPatch_PrmPrmIntersection self-intersection | 21 | the Polyhedron overload, not ported by prmprm |
| Geom2dInt_GInter on one curve | 2 | self-intersection of an extrusion |
| ProjLib_ProjectOnPlane::PerformApprox | 3 | — |

Run it with `cargo test --release -p occt-intss --test intss_inter` (about 55 s, mostly hashing 10.5 M points in
the inf part).

Benchmark: `oracle/intss_bench.cpp` and `cargo run --release -p occt-intss --example bench` (splitmix64, best of 5,
one thread). The checksums are equal on all 12 rows. Rust ns/op relative to OCCT:

- ImpImp: 0.7x (sphere/plane, cone/sphere) and 1.0x (cylinder/cylinder WLines);
- PWalking: 1.1x;
- IntPolyh: 0.5x;
- PrmPrm: 1.1x;
- ImpPrm: 1.15x;
- full IntPatch_Intersection: 0.7x to 1.1x.

## Not ported

- `Dump`.
- The self-intersection of an extrusion: it needs Geom2dInt_GInter on a single curve, which occt-int2d lacks.
- PrmPrm self-intersection: an engine gap.
- ExtPS on extrusion and revolution surfaces, in FUN_TrimInfSurf and CheckSingularPoints.
  occt-extrema has elementary surfaces only.

## Follow-ups

- Integrate Extrema_ExtPExtS/ExtPRevS, then rerun inf/gp: those cases switch on by themselves.
- Integrate PrmPrm's Polyhedron self-intersection once it is ported.
- The ImpPrm call clones D1/D2 (see Design notes). If ImpPrm ever reads tool state back, revisit this.
