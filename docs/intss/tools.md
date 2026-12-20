# IntSurf, Adaptor3d tools, IntPatch tools and IntStart: the helpers of the analytic intersections

These are the small pieces that IntPatch_ImpImpIntersection and IntPatch_ImpPrmIntersection are built from: the
implicit quadric and its tools, the domain (restriction arcs and vertices) of a bounded surface, the sampling tools,
the function "distance to a quadric along an arc", and the two start-point searches of IntStart: on the boundaries
(IntPatch_TheSOnBounds) and inside the domain (IntPatch_TheSearchInside).

## Ported files and Rust modules

| OCCT | Rust (`crates/occt-intss/src/`) |
|---|---|
| IntSurf_Quadric | `intsurf/quadric.rs`: `Quadric` |
| IntSurf_QuadricTool | `intsurf/quadric_tool.rs` |
| IntSurf_PathPoint, IntSurf_PathPointTool | `intsurf/path_point.rs` |
| IntSurf_InteriorPoint, IntSurf_InteriorPointTool | `intsurf/interior_point.rs` |
| IntSurf_Couple | `intsurf/couple.rs` |
| IntSurf::MakeTransition, IntSurf::SetPeriod | `intsurf/util.rs` |
| Adaptor3d_HSurfaceTool (the counts and sample counts; the rest are the adaptor's own methods) | `adaptor/hsurface_tool.rs` |
| Adaptor3d_TopolTool | `adaptor/topol_tool.rs`: `TopolTool` |
| IntPatch_HInterTool (+ Extrema_EPCOfExtPC2d for Project) | `intpatch/hinter_tool.rs` |
| IntPatch_HCurve2dTool::NbSamples | `intpatch/hcurve2d_tool.rs` |
| IntPatch_ArcFunction | `intpatch/arc_function.rs`: `ArcFunction` |
| IntImp_ZerImpFunc as IntPatch_TheSurfFunction | `intpatch/surf_function.rs`: `SurfFunction` |
| IntStart_SearchOnBoundaries as IntPatch_TheSOnBounds, with ThePathPointOfTheSOnBounds and TheSegmentOfTheSOnBounds | `intstart/search_on_boundaries.rs`: `SearchOnBoundaries`, `PathPoint`, `Segment` |
| IntStart_SearchInside as IntPatch_TheSearchInside | `intstart/search_inside.rs`: `SearchInside` |
| math_FunctionSample, math_FunctionAllRoots (with state numbers) | `intstart/all_roots.rs` (private) |

## Public API

```rust
// Quadric and tools
let q = Quadric::from_cylinder(&cyl);            // from_plane / from_sphere / from_cone / from_torus
q.distance(&p); q.gradient(&p); q.val_and_grad(&p); q.value(u, v); q.d1(u, v); q.normale(&p)?; q.parameters(&p);
make_transition(&tg1, &tg2, &normal, &mut t1, &mut t2);  set_period(&s1, &s2)? -> [f64; 4];

// Domain of a bounded surface
let mut tt = TopolTool::new(&surf)?;            // arcs(), init/more/value/next, initialize_arc, vertices, classify
tt.nb_samples()?; tt.sample_point(i)?; tt.sample_pnts(defl, nu, nv)?; tt.is_uniform_sampling()?;

// Sampling and arcs
hinter_tool::nb_samples_u(&s, 0., 0.)?; let mut h = HInterTool::new(); h.nb_sample_points(&s)?; h.sample_point(&s, i)?;
hinter_tool::nb_samples_on_arc(&arc)?; hinter_tool::project(&arc, &p2d)? -> Option<(param, Pnt2d)>;
hcurve2d_tool::nb_samples(&arc, u0, u1)?;

// Start points on the boundaries
let mut f = ArcFunction::new(); f.set_quadric(&q); f.set_surface(&surf);
let mut sob = SearchOnBoundaries::new();
sob.perform(&mut f, &mut tt, tol_boundary, tol_tangency, false)?;
sob.all_arc_solution()?; sob.points(); sob.segments();

// Start points inside
let mut sf = SurfFunction::with_surface(&surf, &q); sf.set_tolerance(tol);
let mut si = SearchInside::new();
si.perform(&mut sf, &surf, &mut tt, epsilon)?;      // or si.perform_from(&mut sf, &surf, u, v)?
si.points();
```

An OCCT exception comes back as `Err`. The function objects (`ArcFunction`, `SurfFunction`) implement the
occt-math traits, which cannot fail: they keep their first evaluation error (`take_error`) and the searches return it.

## Tests

| Oracle / golden / test | Cases | Values | Bit-identical | Worst | Failing queries agreed |
|---|---|---|---|---|---|
| `intss_tools_quad` (Quadric, MakeTransition) | 1,000 quadrics, 3,000 transitions | 379,632 | all | 0 ulps | 456 |
| `intss_tools_surf` (HSurfaceTool, TopolTool, sampling, cone apex) | 500 surfaces | 555,659 | all | 0 ulps | 246 |
| `intss_tools_arc` (HInterTool, HCurve2dTool, ArcFunction) | 280 surfaces, 1,200 2D curves | 130,346 | all | 0 ulps | 0 |
| `intss_tools_sob` (TheSOnBounds) | 900 surface/quadric pairs: 2,772 points, 493 segments, 97 all-arc | 35,633 | all | 0 ulps | 0 |
| `intss_tools_inside` (TheSearchInside, both Performs, TheSurfFunction) | 700 pairs: 18,387 interior points | 189,870 | all | 0 ulps | 0 |

The surfaces cover 14 kinds (elementary, Bezier, B-spline, extrusion, revolution, offset, trimmed) with natural,
reduced and infinite bounds. The boundary and inside oracles mostly use quadrics related to the surface: its own
quadric (coincident restrictions: segments and AllArcSolution), a quadric tangent along a restriction or an iso line, a
plane through the axis, a quadric through a surface point. In the boundary search, 1,127 arc searches went through
IntCurveSurface_HInter (486 of them found points); the rest went through math_FunctionAllRoots.

`oracle/intss_tools_asan.sh` compiles the ported OCCT sources into the five oracles with AddressSanitizer:
all five are clean, and their output equals the goldens.

## Where OCCT's behaviour is undefined, and what the port does

- With No_Exception, `gp_Dir` of a null vector gives NaN where OCCT would throw. The port returns `Err`, and the
  oracles record a NaN result as a failed query.
- Adaptor3d_TopolTool::BSplSamplePnts with NUmin/NVmin <= 4 can flag more or fewer parameters than it allocates
  (a heap overflow or an uninitialised read). The oracles use minimums of 5 or more; the port marks those cases with
  `samples_undefined()`. TopolTool(S) leaves nbVtx uninitialised; the port sets it to 0.
- `(int)` of a NaN or out-of-range double is INT_MIN on x86 (`real_to_int_x86`). RealToInt clamps but turns a NaN
  into INT_MIN.
- SearchOnBoundaries, the tangent-zone scan: `ii <= aNbNodes + 1` overflows when aNbNodes is INT_MAX. This happens
  on an arc whose bounds came from ComputeBoundsfromInfinite. OCCT's loop then does not run; the port wraps the same
  way (`wrapping_add`).
- Sequences read unchecked in OCCT (FunctionAllRoots when a root search fails, ArcFunction::Valpoint out of range)
  give 0 or `Err` here. No oracle case reaches them.
- OCCT sorts SolInfo with std::sort, an insertion sort for up to 16 entries. The port uses a stable sort, which gives
  the same order for equal values.

## Private copies (follow-ups for shared crates)

- `hinter_tool::epc2d`: Extrema_EPCOfExtPC2d, copied from occt-classify's `ext_pc2d.rs` and specialised to
  `Curve2dAdaptor`. Belongs in occt-extrema as a shared 2D instance.
- `search_on_boundaries::cs_inter`: IntCurveSurface_HInter for a conic Adaptor3d_CurveOnSurface against an
  elementary quadric (the IntAna branches). It widens occt-classify's line-only copy. Belongs in an
  occt-intcurvesurface crate with the polygon and polyhedron paths, which are unreachable from here.
- `intstart::all_roots`: math_FunctionSample and math_FunctionAllRoots with state numbers (occt-int2d has a copy
  without them). Belongs in occt-math.

## Not ported

- Adaptor3d_HSurfaceTool::IsSurfG1 (`NotImplemented`).
- TreatLC and IsRegularity in SearchOnBoundaries, and the Edge() accessor: they need a TopoDS_Edge behind the
  domain (BRepTopAdaptor_TopolTool), which Adaptor3d_TopolTool does not have. With this domain OCCT returns at once,
  and so does the port. RecheckOnRegularity therefore has no effect.
- The "already seen arc" branch of SearchOnBoundaries::Perform: IntPatch_HInterTool::HasBeenSeen is always false.
