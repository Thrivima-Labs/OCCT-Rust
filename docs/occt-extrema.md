# occt-extrema: Extrema, ProjLib, GeomProjLib and GeomAPI projections in Rust

`crates/occt-extrema` ports the point-projection and curve-projection layer of OCCT 8.0.2 that the topology needs
first: point-on-curve and point-on-surface extrema, the analytic ProjLib projections, GeomProjLib::Curve2d and
ProjectOnPlane, and GeomAPI's point projectors. Every compared value is bit-identical to OCCT 8.0.2 (0 ulps, budget
0 everywhere). Iterative extrema follow OCCT step by step: the number of solutions, their order, IsDone, IsMin and
every distance and parameter match.

It depends on occt-gp, occt-math, occt-bspl and occt-geom (GeomAdaptor_Curve, and the new GeomAdaptor_Surface and
Geom2dAdaptor_Curve, see docs/occt-geom.md "Follow-ups"). occt-topo depends on it for BRep_Tool::CurveOnPlane.

## OCCT files to Rust modules

| OCCT | Rust |
|---|---|
| Extrema_POnCurv, Extrema_POnSurf | `pon` (`POnCurv`, `POnSurf`) |
| Extrema_CurveTool (the GeomAdaptor_Curve instance) | `curve_tool` |
| Extrema_ExtPElC (line, circle, ellipse, hyperbola, parabola) | `ext_pelc::ExtPElC` |
| Extrema_ExtPC / Extrema_GExtPC, Extrema_EPCOfExtPC, Extrema_PCFOfEPCOfExtPC, Extrema_PCLocFOfLocEPCOfLocateExtPC (math_FunctionRoots sampling, IntervalPerform, AddSol, periodic shifts, the 'end points' rule, TrimmedSquareDistances) | `ext_pc::ExtPC` |
| Extrema_ExtPElS (plane, cylinder, cone, sphere, torus) | `ext_pels::ExtPElS` |
| Extrema_ExtPS (elementary surfaces: TreatSolution, bounds, IsMin bookkeeping) | `ext_ps::ExtPS` |
| GeomAPI_ProjectPointOnCurve | `geom_api::ProjectPointOnCurve` |
| GeomAPI_ProjectPointOnSurf (Extrema_ExtAlgo_Grad path, elementary surfaces) | `ext_ps::ProjectPointOnSurf` |
| ProjLib (Project on gp_Pln/Cylinder/Cone/Sphere/Torus), ProjLib_Projector, ProjLib_Plane/_Cylinder/_Cone/_Sphere/_Torus | `proj_lib` (`Projector`, `Elementary`, `project_plane`..`project_torus`, `sphere_set_in_bounds`) |
| ProjLib_ProjectOnPlane (analytic branches, ProjectPnt/ProjectVec, B-spline/Bezier pole projection, GeomLib_Tool::Parameter) | `proj_lib::project_on_plane::ProjectOnPlane` |
| ProjLib_ProjectedCurve (analytic cases, plane + B-spline/Bezier, periodic framing), ProjLib_ComputeApprox's PlaneProjector | `proj_lib::projected_curve::ProjectedCurve` |
| GeomProjLib::Curve2d (all overloads), ProjectOnPlane | `geom_proj_lib` |

OCCT exceptions become `Err(Error::{NotDone, OutOfRange, NotImplemented, ...})` under the same conditions.
`Error::NotImplemented` marks a branch OCCT takes that is not ported (below); tests skip and count those cases.

## Not ported

- **Approximations:** ProjLib_ComputeApprox / ProjLib_ComputeApproxOnPolarSurface / ProjLib_CompProjectedCurve
  (projection onto a non-elementary surface, or of a curve not lying on the surface), and ProjLib_ProjectOnPlane's
  PerformApprox (offset curves; conics seen at an angle with KeepParametrization; a B-spline result on a periodic
  surface). These return `NotImplemented`.
- **ProjectOnPlane edge cases:** a parabola projected to a line (OCCT dereferences a null handle) and a
  parabola/hyperbola projected along a direction in its plane.
- **Extrema_GenExtPS** and the non-elementary branches of Extrema_ExtPS: Extrema_ExtPExtS (extrusion),
  Extrema_ExtPRevS (revolution), B-spline/Bezier/offset surfaces (GenExtPS grid + math_FunctionSetRoot), and the
  IsoIsDeg degenerate-boundary checks they need. Extrema_ExtPS::TrimmedSquareDistances. GeomAPI_ProjectPointOnSurf
  on those surfaces therefore returns `NotImplemented`.
- **GCPnts_TangentialDeflection**, which Extrema_ExtPC uses for curves with many intervals in some sampling paths;
  those cases are skipped in the golden (233 of 3240).
- Extrema between curves and surfaces (ExtCC, ExtCS, ExtSS), LocateExtPC/LocateExtPS, Extrema_ExtPC2d.

## Tests and agreement

All budgets are 0 ulps. Oracles are in `oracle/extrema*.cpp`, goldens in `goldens/extrema*.json`; generators are
deterministic (splitmix64) and include hard cases: points on the axis of a conic or of revolution (infinitely many
solutions), within 1e-9 of the axis, at a focus, apex, pole or centre, on or near the curve or surface, far away;
random sub-ranges, periodic curves, rational and periodic B-splines.

| Test | Golden (oracle) | What is compared | Result |
|---|---|---|---|
| `occt-extrema/tests/extrema_pc.rs` | `extrema_pc.json` (`extrema_pc.cpp`) | Extrema_ExtPC (whole curve and random ranges) and GeomAPI_ProjectPointOnCurve on lines, conics, Bezier, B-spline (rational, periodic), trimmed and offset curves: IsDone, NbExt, every SquareDistance, IsMin, parameter and point in OCCT's order, TrimmedSquareDistances, the projector's NearestPoint/LowerDistance | 3240 cases, 74,483 values bit-identical, 37 OCCT exceptions agreed, 233 skipped (GCPnts) |
| `occt-extrema/tests/extrema_ps.rs` | `extrema_ps.json` (`extrema_ps.cpp`) | Extrema_ExtPS (natural and random bounds) and GeomAPI_ProjectPointOnSurf on planes, cylinders, cones, spheres, tori: IsDone, NbExt, every SquareDistance, (U, V) and point in order, the nearest result | 3000 cases, 33,911 values bit-identical, 0 errors |
| `occt-extrema/tests/extrema_projlib.rs` | `extrema_projlib.json` (`extrema_projlib.cpp`) | GeomProjLib::Curve2d of lines, rulings, iso circles, meridians, conics, Bezier and B-splines lying on the 5 elementary surfaces (trimmed or not); GeomProjLib::ProjectOnPlane of every curve kind (normal and oblique direction, keep and free): null flag, result kind, bounds, Value + D1 at 5 parameters | 2920 cases, 86,098 values bit-identical, 19 OCCT exceptions agreed, 189 skipped (approximation) |
| `occt-topo/tests/curve_on_plane.rs` | `extrema_curveonplane.json` (`extrema_curveonplane.cpp`) | BRep_Tool::CurveOnSurface falling back to CurveOnPlane for 1780 edges (every curve kind, edge/face locations, scaled) on planes and rectangular trimmed planes | 34,646 values bit-identical, 87 errors agreed, 674 skipped (PerformApprox) |
| `occt-topo/tests/brep_read_geom.rs` | `extrema_brepread.json` (`extrema_brepread.cpp`) | the `.brep` reader on new 2D curve and surface kinds (see docs/occt-topo.md) | 120 cases, 19,816 values bit-identical |
| `occt-topo/tests/shapes.rs` | `topo_shapes.json` | the 160 values that waited on CurveOnPlane | now compared: 48,910/48,910 bit-identical, 0 skipped |

Total for this work: 248,954 values bit-identical across the five extrema goldens (plus the 160 topo values), and
the two adaptor goldens in docs/occt-geom.md (595,998 + 259,692 values).

Run: `cargo test --release -p occt-extrema -p occt-topo -- --nocapture`. `EXT_CASE=<index>` prints the Rust and
OCCT vectors of one case. Regenerate: `make -C oracle bin/<name> && oracle/bin/<name> > goldens/<name>.json`.

### Things that had to match exactly

- `gp_Dir * gp_Vec` in ProjLib_ProjectOnPlane::ProjectVec converts the vector to a `gp_Dir` (renormalizing it)
  before the dot product. Doing the plain dot product was up to 254 ulps off; the port renormalizes too.
- Extrema_ExtPC's sampling (math_FunctionRoots on the distance derivative per interval), the order in which it adds
  end points and periodic shifts, and its `IsMin` evaluation are kept line for line; counts and order agree in every
  case.
- The oracles keep OCCT UB out of the goldens: Extrema_ExtPC with a range whose start exceeds its end (segfault),
  and ProjLib_ComputeApprox on curves not lying on the surface (segfault in 8.0.2; those cases are not generated).

## Benchmarks

`cargo run --release -p occt-extrema --example bench` and `make -C oracle bin/extrema_bench && oracle/bin/extrema_bench`:
same objects, same inputs (splitmix64, seed 0xe7b3), best of 5 runs over 1024 inputs. Every checksum is equal to
OCCT's. Workspace release profile, no LTO; single run on the shared development laptop (expect ±15%).

| op | OCCT ns | Rust ns | OCCT/Rust |
|---|---:|---:|---:|
| adaptor_d0_plane | 5.7 | 3.0 | 1.89 |
| adaptor_d1_plane | 12.8 | 5.4 | 2.39 |
| adaptor_d0_cylinder | 17.2 | 16.6 | 1.03 |
| adaptor_d1_cylinder | 23.5 | 20.8 | 1.13 |
| adaptor_d0_cone | 26.9 | 24.2 | 1.11 |
| adaptor_d1_cone | 33.3 | 30.3 | 1.10 |
| adaptor_d0_sphere | 27.6 | 25.6 | 1.08 |
| adaptor_d1_sphere | 32.8 | 29.8 | 1.10 |
| adaptor_d0_torus | 27.4 | 25.4 | 1.08 |
| adaptor_d1_torus | 34.4 | 34.5 | 1.00 |
| adaptor_d0_bspline (bicubic 9x9 poles) | 231.8 | 267.2 | 0.87 |
| adaptor_d1_bspline | 250.3 | 279.3 | 0.90 |
| extpc_line | 136.8 | 101.3 | 1.35 |
| extpc_circle | 358.0 | 245.0 | 1.46 |
| extpc_ellipse | 700.1 | 531.0 | 1.32 |
| extpc_bezier (6 poles) | 3966.9 | 4531.0 | 0.88 |
| extpc_bspline (cubic, 19 spans) | 29954.7 | 28322.8 | 1.06 |
| extps_plane | 167.2 | 60.7 | 2.75 |
| extps_cylinder | 908.8 | 143.7 | 6.32 |
| extps_cone | 1250.6 | 206.4 | 6.06 |
| extps_sphere | 1487.5 | 182.1 | 8.17 |
| extps_torus | 2263.8 | 330.0 | 6.86 |
| projlib_curve2d_circle | 220.7 | 165.6 | 1.33 |
| projlib_curve2d_bspline | 935.1 | 448.7 | 2.08 |
| projlib_onplane_bspline | 541.5 | 356.6 | 1.52 |

Geometric mean OCCT/Rust: 1.67 over 25 ops.

Reading the table:
- **ExtPS is 3–8x faster:** most likely set-up cost. OCCT's Extrema_ExtPS carries GenExtPS, ExtPExtS and ExtPRevS
  members and handles even for an elementary surface; the port builds only what the surface kind needs. The
  arithmetic (ExtPElS) is the same, as the equal checksums show. Not profiled.
- **ExtPC on analytic curves and the ProjLib calls are 1.3–2x faster:** fewer heap allocations (no handles, no
  NCollection sequences for the solutions).
- **B-spline surface adaptor D0/D1 (0.87–0.90) and Bezier ExtPC (0.88)** are slower: the span cache and Bezier
  evaluation in occt-bspl (same gap as occt-geom's Bezier D1/D2, see docs/occt-geom.md).

## Gaps and follow-ups

- Port Extrema_GenExtPS, ExtPExtS and ExtPRevS so that point-on-surface projection covers every surface.
- Port GCPnts_TangentialDeflection (unblocks the 233 skipped ExtPC cases).
- Port the ProjLib approximations (ProjLib_ComputeApprox, ProjectOnPlane::PerformApprox) through AppCont/AppParCurves;
  they unblock the 674 skipped CurveOnPlane edges and the 189 skipped projlib cases.
- Extrema_ExtPS::TrimmedSquareDistances, LocateExtPC/LocateExtPS, ExtCC/ExtCS/ExtSS, the 2D extrema.
- Speed: occt-bspl's Bezier evaluation and the B-spline surface cache (see the benchmark notes).
