# occt-extrema2

The rest of OCCT 8.0.2 Extrema, GeomBndLib surface boxes, BRepExtrema, and the IntCurveSurface polyhedral path
on top of occt-extrema. Part one: point/surface extrema on every surface kind (`Extrema_GenExtPS` with Grad and
Tree, `Extrema_GenLocateExtPS`, `Extrema_ExtPExtS`, `Extrema_ExtPRevS`, the full `Extrema_ExtPS` dispatcher,
`GeomAPI_ProjectPointOnSurf`) and curve/curve extrema in 3D (`Extrema_ExtElC` for every line/conic pair and
coplanar circles, `Extrema_ECC` = `Extrema_GGenExtCC` with `math_GlobOptMin`, `Extrema_ExtCC` with
`PrepareResults` / `PrepareParallelResult`, `GeomAPI_ExtremaCurveCurve` with the `Total*` queries). Part two: 2D
curve/curve (`Extrema_ExtElC2d` for every pair, `Extrema_ExtCC2d` with `Extrema_ECC2d`,
`Geom2dAPI_ExtremaCurveCurve`), `Extrema_ExtPC2d`, `Extrema_LocateExtPC` and `LocateExtPC2d`, curve/surface
(`Extrema_ExtElCS`, `Extrema_ExtCS`, `Extrema_GenExtCS` with its three `math_PSO` starts,
`Extrema_GenLocateExtCS`, `GeomAPI_ExtremaCurveSurface`) and surface/surface (`Extrema_ExtElSS` planes,
`Extrema_ExtSS`, `Extrema_GenExtSS` with `math_BFGS`, `Extrema_GenLocateExtSS`, `GeomAPI_ExtremaSurfaceSurface`).
Part three: `GCPnts_TangentialDeflection` (lifting all 9 skipped `extrema2_cc2d` records), `GeomBndLib_Surface::Box`
for every surface kind (lifting all 425 skipped `extrema2_cs` records), `BRepBndLib::Add` for every surface kind,
`BRepExtrema` (`DistShapeShape`, `DistanceSS`, `ExtPC`/`ExtPF`/`ExtCC`/`ExtCF`/`ExtFF`, `SolutionElem`,
`SupportType`), `GeomGridEval_BezierSurface` V-isoline, `GeomGridEval_OffsetSurface` non-singular B-spline basis
D1 grid, and the full `IntCurveSurface` polyhedral path (`HInter`, `ThePolyhedronOfHInter`, `ThePolygonOfHInter`,
`TheInterferenceOfHInter`, `TheExactHInter`, `TheCSFunctionOfHInter`, `TheQuadCurvExactHInter`,
`Adaptor3d_TopolTool::BSplSamplePnts`, `Intf_Tool::LinBox`/`HyprBox`/`ParabBox`, `Bnd_BoundSortBox`,
`GeomAPI_IntCS`, and `IntCurvesFace_Intersector` with `UseBToler = false`), plus a demo running
`CurvesFaceIntersector` on every face and line query of `goldens/classify_lines.json` (lifting all 363 skipped
free-form line queries from `occt-classify`).

Headline: **nine differential tests (eight goldens plus `classify_lines_demo`), 52,631 records, 978,564 values
compared, all bit-identical (0 ulps)**; every solution count, order, `IsDone`, `IsParallel`, `TransitionOnCurve`,
and `TopAbs_State` equal; curve evaluation counts equal for every `Extrema_ExtCC`, `ExtCC2d`, `ExtCS` and
`LocateExtPC` run (D0, D1, D2 and DN separately); **2,426 OCCT throws agreed** (`StdFail_NotDone`, `OutOfRange`,
`UndefinedValue`, etc.). ASan/UBSan clean on all oracles (including `extrema2_dss` and `extrema2_ics`), sanitized
output byte-identical to the goldens. Speed against OCCT (Rust / OCCT): ExtCC elem 1.04x, ExtCC ECC 1.01x, ExtCS
1.03x, ExtSS 0.86x, DistShapeShape 0.97x, HInter 1.00x. `cargo clippy -p occt-extrema2 --all-targets -- -D warnings`
clean.

## Design notes

- OCCT's templates on `Adaptor3d_Curve` are generic code here over occt-extrema's `CurveTool` trait. The curve
  extrema also need `IsClosed` / `Degree` / `NbPoles` / `IsRational`, so `curve::Curve3: CurveTool` adds them; it is
  implemented for `GeomAdaptorCurve` and for `curve::AdCurve`, a view of occt-brepadaptor's `CurveAdaptor`
  (`BRepAdaptor_Curve`, `CompCurve`, ...; a newtype because of the orphan rule).
- `math_GlobOptMin` takes the function per call instead of holding a pointer, and the caller says which interfaces it
  has (`FuncKind`) where OCCT uses `dynamic_cast`.
- `NCollection_CellFilter` in `Extrema_GGenExtCC` is a scan over the stored points with OCCT's exact test (the cell
  index, truncated and `INT_MAX`-wrapped as OCCT computes it, inside the box's index range on both axes, and the
  square distance under the tolerance), so the answer is the same without the hash map. In `math_GlobOptMin`, OCCT's
  cell-filter branch of `isStored` (above 200 solutions) always answers "not stored": the port returns `false`
  without the filter.
- `GeomGridEval` (OCCT 8's batched grid evaluation used by `Extrema_GenExtPS` and `IntCurveSurface` polyhedra) is
  ported in `grid_eval`, including `BezierSurface` V-isoline (via `occt_geom::BezierSurface::v_iso`),
  `BSplineSurface` D0/D1, and `OffsetSurface` (equivalent surface fast path plus non-singular B-spline basis D1
  grid, falling back to `o.d0(u, v)` at singular points).
- `Extrema_GGenExtCC` is one generic implementation for 2D and 3D: `gen_ext_cc::CcCurve` gives the dimension, the
  derivatives as `[f64; 3]` (z = 0 in 2D), the length (GCPnts in 3D and 2D) and the point/curve projector the
  parallel test uses (`Extrema_ExtPC` / `ExtPC2d`).
- `Extrema_GLocateExtPC` / `GenLocateExtPC` are one macro (`locate_ext_pc!`) instantiated for 3D (occt-extrema's
  types) and 2D (this crate's copy of occt-classify's 2D point/curve code, `extrema2d` and `ext_pc2d`).
- `Extrema_ExtCS` and `ExtSS` take the surface as occt-brepadaptor's `SurfaceAdaptor` and the curve as any `Curve3`.
- `math_PSO`'s given-particles Perform and the particle pool are in `pso` (private). `gcpnts_td` holds a private
  copy of `GCPnts_TangentialDeflection` whose PSO borders multiply by the reciprocal, matching OCCT's
  `math_Vector::Divided`.
- `BRepExtrema_DistShapeShape` executes OCCT's task split sequentially (`DistShapeShape::set_nb_threads` takes the
  thread pool size `OSD_ThreadPool::DefaultPool()->NbThreads()` would report, because solution ordering depends on
  the split).
- `int_cs` ports the polyhedral path as self-contained modules: `polygon`, `polyhedron`, `intf` (`Intf_Tool`,
  OCCT 8's voxel-grid `Bnd_BoundSortBox`, `Intf_InterferencePolygonPolyhedron`), `exact` (`TheCSFunctionOfHInter`,
  `TheExactHInter`, `TheQuadCurvExactHInter`), `all_roots` (private copy of `occt-int2d`'s `math_FunctionAllRoots`),
  `quadric` (private copy of `occt-intss`'s `IntSurf_Quadric`), `curves_face` (`IntCurvesFace_Intersector` with
  `UseBToler = false`), and `HInter` / `IntCS` in `mod.rs`. `BSplSamplePnts` takes the trimmed parameter bounds
  directly without mutating the surface.
- `int_cs/apart.rs` is not in OCCT. OCCT refines every start point of a curve and a B-spline patch, also where there
  is nothing to find, as between an edge of a screw thread and the flank beside it. When the first start leads nowhere,
  the port tries to prove that the two stay further apart than 2e-7 and what rounding may hide, and then skips the
  others: they would find nothing. Without a proof within a limited number of steps they are all refined as in OCCT, so
  the points found are the same. Only the poles that matter for the range in question are read, and a curve on a surface
  that passes for a plane is left alone (`Curve3::is_as_recognised`): its type says less than its points do.
  Inside a parallel loop the starts are shared among idle threads and the points keep their order.

## Ported files

| OCCT 8.0.2 | Rust module |
|---|---|
| `Extrema_GenExtPS`, `Extrema_FuncPSNorm`, `Extrema_POnSurfParams` | `gen_ext_ps`, `func_ps`, `pon` |
| `NCollection_UBTree`, `NCollection_UBTreeFiller` (+ `std::mt19937`), `Bnd_Sphere` selectors | `ubtree` |
| `GeomGridEval_Surface` / `_Curve` and per-kind evaluators (incl. Bezier V-iso, BSpline D0/D1, Offset D0) | `grid_eval` |
| `Extrema_GenLocateExtPS`, `Extrema_FuncPSDist` | `gen_locate_ext_ps` |
| `Extrema_ExtPExtS`, `Extrema_ExtPRevS`, `Extrema_ExtPS`, `GeomAPI_ProjectPointOnSurf` | `ext_ps` |
| `Extrema_ExtElC` (all constructors) | `ext_elc` |
| `Extrema_GGenExtCC` (`Extrema_ECC`), `Extrema_GlobOptFuncCCC2`, `NCollection_CellFilter` (as a scan) | `gen_ext_cc` |
| `math_GlobOptMin` | `glob_opt_min` |
| `GCPnts_AbscissaPoint::Length`, `CPnts_AbscissaPoint::Length` | `gcpnts` |
| `GCPnts_TangentialDeflection` (for `Extrema_Curve2dTool::DeflCurvIntervals`) | `gcpnts_td` |
| `Extrema_ExtCC`, `GeomAPI_ExtremaCurveCurve` | `ext_cc` |
| `Adaptor3d_Curve` extras, `BRepAdaptor` curve view, `Geom2dAdaptor_Curve` extras | `curve` |
| `Extrema_ExtElC2d` (all pairs) | `ext_elc2d` |
| `Extrema_ExtCC2d` (`Extrema_ECC2d` = `Extrema_GGenExtCC` in 2D), `Geom2dAPI_ExtremaCurveCurve` | `ext_cc2d` |
| `Extrema_Curve2dTool`, `Extrema_ExtPElC2d`, `Extrema_POnCurv2d` | `extrema2d` |
| `Extrema_FuncExtPC2d`, `GenExtPC2d`, `ExtPC2d` | `ext_pc2d` |
| `Extrema_GLocateExtPC`, `Extrema_GenLocateExtPC` (`LocateExtPC`, `LocateExtPC2d`) | `locate_ext_pc` |
| `GCPnts_AbscissaPoint::Length` in 2D | `gcpnts` |
| `Extrema_ExtElCS`, `FuncExtCS`, `GlobOptFuncCS/ConicS/CQuadric`, `GenExtCS`, `GenLocateExtCS` | `ext_elcs`, `gen_ext_cs` |
| `Extrema_ExtCS`, `GeomAPI_ExtremaCurveSurface` | `ext_cs` |
| `math_PSO` (given particles), `math_PSOParticlesPool`, `math_BullardGenerator` | `pso` |
| `Extrema_ExtElSS` (planes), `FuncExtSS`, `FuncDistSS`, `GenExtSS`, `GenLocateExtSS`, `ExtSS`, `GeomAPI_ExtremaSurfaceSurface` | `ext_ss` |
| `GeomBndLib_*Surface::Box` (all surface kinds: elementary, Bezier, BSpline, revolution, extrusion, offset, other, sampled, infinite) | `bnd_surface` |
| `BRepBndLib::Add` (every surface kind, without triangulation) | `brep_bnd` |
| `BRepExtrema_SupportType`, `SolutionElem`, `ExtPC`, `ExtPF`, `ExtCC`, `ExtCF`, `ExtFF`, `DistanceSS`, `DistShapeShape` | `brep_extrema` |
| `IntCurveSurface_HInter`, `TheHCurveTool`, `GeomAPI_IntCS`, `Adaptor3d_TopolTool::BSplSamplePnts` | `int_cs` (`mod.rs`) |
| `IntCurveSurface_ThePolygonOfHInter` | `int_cs::polygon` |
| `IntCurveSurface_ThePolyhedronOfHInter` | `int_cs::polyhedron` |
| `Intf_SectionPoint`, `Intf::PlaneEquation`, `Intf_Tool` (`LinBox`, `HyprBox`, `ParabBox`), `Bnd_BoundSortBox`, `Intf_InterferencePolygonPolyhedron` | `int_cs::intf` |
| `IntCurveSurface_TheCSFunctionOfHInter`, `TheExactHInter`, `TheQuadCurvExactHInter` | `int_cs::exact` |
| `IntCurvesFace_Intersector` (`UseBToler = false`), `BRepTopAdaptor_TopolTool::NbSamplesU/V` | `int_cs::curves_face` |
| `math_FunctionSample`, `math_FunctionAllRoots` (private copy from `occt-int2d`) | `int_cs::all_roots` |
| `IntSurf_Quadric` (private copy from `occt-intss`) | `int_cs::quadric` |

## How bit-identity is kept

- glibc libm for `sin`/`cos`/`asin`/`log`/`sqrt`; `sincos` where `GeomGridEval` calls it; no FMA (oracles built
  with `-ffp-contract=off`, OCCT without FMA).
- `math_Vector / x` is `Multiplied(1. / x)` in OCCT: the PSO borders of `Extrema_GenExtCS` and `gcpnts_td`
  multiply by the reciprocal. Dividing gave 1-ulp differences on border solutions.
- Every expression keeps OCCT's evaluation order (`-2 * R * r * Dx * Dy` is `((-2R)r)Dx)Dy`, `std::min` / `std::max`
  as `b < a ? b : a` / `a < b ? b : a`).
- OCCT members typed `gp_Vec` that are converted to `gp_Dir` are re-normalised at every conversion
  (`Extrema_ExtPExtS::myDirection`): the port keeps both the vector and the normalised direction.
- `gp_Dir::SetCoord` / `gp_Dir(x, y, z)` without the zero check (`util::dir_nc`), as the release build computes.
- Functions that refuse a point (out of parameter ranges) leave their outputs untouched, as OCCT's do.
- `math_GlobOptMin::ComputeInitSol` passes the same vector as start and result to `computeLocalExtremum`, so each
  solver (Newton, then BFGS, then Powell) starts where the previous one stopped: kept.
- `Extrema_ExtCC` evaluates `SquareDistance` only for the solutions kept in the parameter ranges.
- `Geom_BezierSurface::VIso` checks `myVRational` (not `myURational`) when constructing the rational isoline;
  `occt_geom::BezierSurface::v_iso` already reproduces that faithfully.
- `Intf_Tool::Inters3d` keeps OCCT's exact sort/dedup loop (including the `IsEqual` check inside the inner loop).
- `Adaptor3d_TopolTool::BSplSamplePnts` keeps OCCT's exact `myMinPnts = 4` branch and `j` loop-variable handling.

## Exceptions and the release build

OCCT exceptions are `Err(Error)`: `NotDone` / `OutOfRange` for accessors, `Construction` for `Bnd_Range(last < first)`
in `PrepareParallelResult`, wrapped errors from the dependency crates. `*_Raise_if` checks compiled out of the
release build are not raised: their inputs are avoided by the oracles instead (below). `Extrema_ExtCC::Points` on a
parallel result whose points are missing reads past OCCT's sequence; the port returns `Err(OutOfRange)` and the
oracle does not ask for points of a parallel result.

## Different from OCCT

- `DistShapeShape`: a point inside a solid of a compound is at distance 0, as it is inside a single solid. Booleans
  hand over compounds. OCCT looks at the shape's own type alone and measures to the skin of such a compound. Three of
  the golden's records are of this kind (`tests/extrema2_dss.rs`).

## Faithful quirks kept on purpose

- `Extrema_ExtCS`, line branch with a degenerate clipped range: the curve point stored with each solution is
  `PC.Value()` of a default-constructed `Extrema_POnCurv`, i.e. the origin.
- `Extrema_GenExtCS::GlobMinConicS`, bad-solution check: `aF(2)`, `aF(3)` use the derivatives and `PcPs` of the
  *last* neighbour evaluated in the 3×3 loop, not of the PSO point.
- `Extrema_ExtElC2d::IsParallel` throws `StdFail_NotDone` when the pair was not done, and `Extrema_ExtCC2d` calls
  it unconditionally: those pairs throw from the constructor in OCCT (`Err(NotDone)`, 22 records).
- `Extrema_ExtCC2d::Points` / `ExtElCS::Points` / `ExtCS::Points` / `ExtSS::Points` of a parallel result read
  missing points: `Err(OutOfRange)` here; OCCT throws or reads garbage (30 cs + 7 ss records agree on the throw).
- `Extrema_LocateExtPC` on elementary curves runs `Extrema_ExtPC` with tolerance `Resolution(Confusion)` and keeps
  the extremum nearest to `U0` (the last one on ties).
- `Extrema_GGenExtCC` on an untrimmed hyperbola (adaptor interval ±2e100) never returns: `cosh` overflows, distance
  is NaN and `math_GlobOptMin`'s step becomes NaN. The oracle keeps hyperbolas out of `Extrema_ECC` pairs.
- `Extrema_GGenExtCC` uses the adaptors' own intervals (the whole curve), not the requested ranges, for its interval
  split; `math_GlobOptMin` keeps its solutions and best value across all interval pairs.
- `GeomAPI_ExtremaCurveCurve::TotalPerform` compares every end-point distance with the distance found *before* the
  end-point checks (`aTotalDist2` is not updated), so a later, larger candidate can replace a better one.
- `math_GlobOptMin`'s cell-filter `isStored` above 200 solutions never reports a duplicate.
- `BRepExtrema_DistShapeShape`'s `DistanceFunctor` ignores the stored `ExtFlag` / `ExtAlgo` and builds
  `BRepExtrema_DistanceSS` with the default `MinMax` / `Grad`: kept.
- `IntCurveSurface` clamps surface bounds to `±1e50` before calling the branch functions, so `EstLimForInf*` is
  unreachable from `Perform`.

## OCCT undefined behaviour excluded from the goldens

- `math_GlobOptMin::ComputeInitSol` reads an uninitialised `aVal` when the centre of the global box lies outside
  the curves' parameter ranges (run-to-run evaluation counts). The port uses `0.0`; the oracle keeps circle ranges
  that go to `Extrema_ECC` inside `[0, 2π]`.
- `Extrema_ExtCC::Points` on parallel results (above).
- `Extrema_ExtCC2d::TrimmedSquareDistances` of a pair that is not done returns uninitialised members: the oracle
  only records them when done.
- `TRIM_INFINIT_FACE` when projection is not done (uninitialised in OCCT) and `PERFORM_C0` when the other edge has
  no 3D curve (null handle dereference in OCCT): `Err(NotImplemented)` in the port, avoided in the oracle.
- ASan/UBSan (`-fsanitize=address,undefined -fno-sanitize-recover=undefined`): clean with byte-identical output on
  all eight oracles — `extrema2_ps`, `extrema2_cc`, `extrema2_cc2d`, `extrema2_loc`, `extrema2_cs`, `extrema2_ss`,
  `extrema2_dss`, and `extrema2_ics`. (`extrema2_ics.cpp` wraps `face(r, fam, info)` in `try/catch` because
  `ba::bsurf(r)` occasionally produces a C0 B-spline for family 15, where `Geom_OffsetSurface` legitimately throws
  `Standard_ConstructionError: Offset with no C1 Surface`.) Note: OCCT libraries themselves are not instrumented,
  so uninitialised reads inside OCCT are not visible to ASan.

## Private helpers (follow-ups for other crates)

- `extrema2d`, `ext_pc2d`: verbatim copies of `occt-classify`'s 2D point/curve modules; belong in `occt-extrema`.
- `pso`, `gcpnts_td::pso`: `math_PSO`, `math_PSOParticlesPool`, `math_BullardGenerator`; belong in `occt-math`
  (with `occt-brepbuilder2`'s copy, which divides where OCCT multiplies by the reciprocal).
- `gcpnts`, `gcpnts_td`: `GCPnts_AbscissaPoint::Length` and `GCPnts_TangentialDeflection`; should merge with
  `occt-brepbuilder2`'s `GCPnts` port in a lower crate.
- `bnd_surface`, `brep_bnd`: `GeomBndLib_Surface::Box` for all surface kinds and `BRepBndLib::Add`; belong in
  `occt-bnd`.
- `util::dir_nc`, `dir2d_nc`: belong in `occt-gp` as public unchecked constructors.
- `ext_elc`: line/line, line/circle, line/ellipse copied from `occt-classify`'s `ext_cc.rs`; `occt-classify` could
  use this crate's full `ExtElC` / `ExtCC`.
- `glob_opt_min`: `math_GlobOptMin` belongs in `occt-math`.
- `curve::Curve3`: `IsClosed`/`Degree`/`NbPoles`/`IsRational` belong in `occt-extrema`'s `CurveTool`.
- `int_cs::all_roots`: private copy of `occt-int2d`'s `math_FunctionAllRoots`; belongs in `occt-math`.
- `int_cs::quadric`: private copy of `occt-intss`'s `IntSurf_Quadric`; `occt-intss` depends on this crate.
- `int_cs::intf::BoundSortBox`: `Bnd_BoundSortBox` belongs in `occt-bnd`.
- `occt-extrema`: `ExtPC::initialized` builds its `GenExtPC` with `with_curve`, running `SearchOfTolerance` (11 D1
  evaluations on a free-form curve) once more than OCCT's default-constructed member.

## Tests and agreement

| test / golden | cases | records | values | bit-identical | worst ulps | skipped | OCCT throws agreed |
|---|---|---:|---:|---:|---:|---:|---:|
| `extrema2_ps` (`oracle/extrema2_ps.cpp 20`) | 400 faces, 16 families | 2,400 | 274,687 | 100% | 0 | 0 | 0 |
| `extrema2_cc` (`oracle/extrema2_cc.cpp 30`) | 510 curve pairs, 7 kinds | 1,530 | 44,606 | 100% | 0 | 0 | 0 |
| `extrema2_cc2d` (`oracle/extrema2_cc2d.cpp 40`) | 760 2D curve pairs, 8 kinds | 7,556 | 137,498 | 100% | 0 | 0 | 22 |
| `extrema2_loc` (`oracle/extrema2_loc.cpp 600`) | 589 curves, every kind | 7,068 | 37,170 | 100% | 0 | 0 | 96 |
| `extrema2_cs` (`oracle/extrema2_cs.cpp 50`) | 800 face/curve pairs, 16 families | 5,600 | 61,795 | 100% | 0 | 0 | 40 |
| `extrema2_ss` (`oracle/extrema2_ss.cpp 50`) | 800 face pairs | 4,000 | 59,897 | 100% | 0 | 0 | 7 |
| `extrema2_dss` (`oracle/extrema2_dss.cpp`) | 520 shape pairs | 15,455 | 155,004 | 100% | 0 | 63 | 2,253 |
| `extrema2_ics` (`oracle/extrema2_ics.cpp 24`) | 576 face/curve pairs, 17 families | 4,608 | 190,057 | 100% | 0 | 0 | 8 |
| `classify_lines_demo` (`goldens/classify_lines.json`) | 4,414 line queries on all faces | 4,414 | 17,850 | 100% | 0 | 0 | 0 |
| **Total** | | **52,631** | **978,564** | **100%** | **0** | **63** | **2,426** |

`extrema2_dss` breakdown: `box` 9,794 (0 skipped), `cc` 383 (0 skipped), `cf` 217 (0 skipped), `dss` 1,482 (63
skipped), `ff` 175 (0 skipped), `pc` 356 (0 skipped), `pf` 212 (0 skipped), `ss` 2,836 (0 skipped). Done, inner,
and count are equal in 1,482 of 1,482 `DistShapeShape` runs. The 63 skipped `dss` records (`cls_solid` 24,
`solid_edge` 15, `solid_face` 6, `solid_overlap` 6, `solid_solid` 6, `compound` 3, `solid_vertex` 3) all call
`occt_classify::brep_class3d::SolidClassifier`, which lacks the polyhedral path (now available here in `int_cs`).

`extrema2_ics` covers 576 cases (24 families weighted to non-analytic surfaces × 24 cases), each with 8 records:
`hi` (`HInter::Perform`), 2× `ph` (`Polyhedron`, `Polygon`, `Interference` section points, boxes, deflections),
2× `pp` (`HInter::Perform(curve, polygon, surface, polyhedron)`), `api` (`GeomAPI_IntCS`), and 2× `ifs`
(`IntCurvesFace_Intersector`, restricted and unrestricted). All 4,608 records run with 0 skipped and 0 ulps.

`classify_lines_demo` runs `occt_extrema2::int_cs::curves_face::CurvesFaceIntersector` on all 4,414 face/line
queries in `goldens/classify_lines.json`, including all 363 free-form face queries that `occt-classify` skips:
4,414/4,414 matched, 17,850/17,850 values bit-identical (0 ulps).

Run: `cargo test --release -p occt-extrema2 -- --nocapture` (10 tests incl. unit test, ~40 s).
`cargo clippy -p occt-extrema2 --all-targets -- -D warnings` is clean.

## Benchmarks

`oracle/bin/extrema2_bench` (ExtCC) and `E2_BENCH=1 oracle/bin/extrema2_{cs,ss,dss,ics}` (stderr, best of 5)
against `cargo run --release -p occt-extrema2 --example bench`:

| op | OCCT ns/op | Rust ns/op | Rust / OCCT | Checksum |
|---|---:|---:|---:|---|
| `ExtCC` line/conic, circles (510 pairs, kinds 0–3) | 2,121,299 | 2,204,331 | 1.04 | equal (`3.76921233522198359e+13`) |
| `ExtCC` `Extrema_ECC` (kinds 4–6) | 8,951,359 | 9,070,876 | 1.01 | equal (`1.21844491680957285e+13`) |
| `ExtCS` (first `cs` record, 800 cases) | 220,260 | 227,774 | 1.03 | equal (`1.85011825059662675e+15`) |
| `ExtSS` (first `ss` record, 800 cases) | 225,703 | 194,583 | 0.86 | equal (`1.07620932991543219e+14`) |
| `DistShapeShape` (first 60 cases) | 2,740,809 | 2,659,211 | 0.97 | Rust `1.86757944851528504e6` vs OCCT `1.86758295474772155e+06` (diff 3.506: skipped `SolidClassifier` cases) |
| `HInter::Perform` (576 cases) | 2,398,475 | 2,390,861 | 1.00 | equal (`9.52935780006322428e+05`) |

## Not ported

- `GeomGridEval_OffsetCurve` (offset curve grids) and `GeomGridEval_OffsetSurface::EvaluateGrid` D1-grid path for
  non-B-spline bases (non-BSpline non-equivalent offsets fall back to point evaluation; singular points fall back
  to `o.d0(u, v)`).
- Point/surface and surface-side evaluation counts (counting in OCCT would change `GeomGridEval`'s dispatch).
- `Extrema_ExtElCS` line/cone, line/torus, circle/cone, circle/torus (throw `Standard_NotImplemented` in OCCT
  too and are never called by `Extrema_ExtCS`); `Extrema_ExtElSS`'s non-plane pairs.
- `BRepExtrema_Poly` (meshes), proximity / self-intersection tools, triangle sets (shapes here carry no
  triangulation).
- `IntCurveSurface` `EstLimForInf*` (unreachable from `Perform` due to ±1e50 clamping);
  `IntCurvesFace_Intersector` `UseBToler = true` branch.
- `BRepClass3d_SolidClassifier` on solids with free-form faces (lives in `occt-classify`; wiring it to `int_cs`
  will lift the 63 skipped `extrema2_dss` records and the 11 skipped solids in `occt-classify`).

## Gaps and follow-ups

- Wire `int_cs::curves_face::CurvesFaceIntersector` into `occt-classify`'s `BRepClass3d_SolidExplorer` (lifting
  all 11 skipped solids in `occt-classify` and all 63 skipped `extrema2_dss` records here, and matching the
  `DistShapeShape` benchmark checksum).
- Layering cleanup: move the private helpers listed above (`extrema2d`/`ext_pc2d`, `pso`, `gcpnts`/`gcpnts_td`,
  `bnd_surface`/`brep_bnd`, `glob_opt_min`, `all_roots`, `BoundSortBox`, `dir_nc`, `CurveTool` extras) to their
  proper lower crates; fix `occt-extrema`'s extra `SearchOfTolerance` call and `occt-brepbuilder2`'s PSO division.
