# IntPolyh: polyhedral pre-intersection of two parametric surfaces

`crates/occt-intss/src/intpolyh/` ports the whole OCCT 8.0.2 IntPolyh package
(`ModelingAlgorithms/TKGeomAlgo/IntPolyh`, about 7,800 lines of C++). It is the first stage of
IntPatch_PrmPrmIntersection: it meshes both surfaces, refines the triangles that may meet and intersects them, then
chains the triangle/triangle points into section lines and tangent zones. Those become the walking start points.

## Ported files and Rust modules

| OCCT | Rust |
|---|---|
| IntPolyh_Array.hxx (NCollection_DynamicArray), Point, Edge, Couple, StartPoint, SectionLine, PointNormal, the ArrayOf* typedefs | `types.rs`: `PolyArray<T>`, `Point`, `Edge`, `Couple`, `StartPoint`, `SectionLine`, `PointNormal` |
| IntPolyh_Triangle.cxx | `triangle.rs`: `Triangle` and the refinement free functions (`middle_refinement`, `multiple_middle_refinement`, ...) |
| IntPolyh_Tools.cxx | `tools.rs`: `is_enlarge_possible`, `make_sampling`, `compute_deflection`, `fill_array_of_point_normal` |
| IntPolyh_MaillageAffinage.cxx | `maillage.rs`: `Mesh`, `MaillageAffinage`, `tri_contact`, `triangle_edge_contact`, the couple/start-point chaining |
| IntPolyh_Intersection.cxx | `intersection.rs`: `PolyhIntersection`, `PolyhPoint`, `PassInfo`, `compute_intersection` |
| GeomGridEval_Surface (used through IntCurveSurface_ThePolyhedronOfHInter in ComputeDeflection) | `grid_eval.rs`: a private copy (see below) |

## Public API (for IntPatch_PrmPrmIntersection)

```rust
use occt_intss::intpolyh::PolyhIntersection;
let r = PolyhIntersection::new(&s1, nbsu1, nbsv1, &s2, nbsu2, nbsv2)?;      // IntPolyh_Intersection(S1,NbSU1,NbSV1,S2,...)
let r = PolyhIntersection::with_params(&s1, &u1, &v1, &s2, &u2, &v2)?;       // the constructor with sampling params
r.is_done(); r.is_parallel(); r.nb_section_lines();
r.nb_points_in_line(l);              // 1-based like OCCT
r.get_line_point(l, p) -> PolyhPoint // {x,y,z,u1,v1,u2,v2,incidence}
r.nb_tangent_zones(); r.nb_points_in_tangent_zone(t) /* always 1, as OCCT */; r.get_tangent_zone_point(t, 1);
r.section_line(l) / r.tangent_zone(t) // the raw StartPoint data (triangles, edges, lambdas, chain list)
```

`s1`, `s2` are `crate::adaptor::Surface` (what `BRepAdaptorSurface::to_surface()` gives). `PolyhIntersection::new_default`
is the 10x10 constructor. The pipeline pieces (`MaillageAffinage`, `compute_intersection`, `tools::*`) are public so a
caller (and the tests) can run single passes; `adv_required`, `adv_used`, `passes` report which branch ran.

## Design notes

- **IntPolyh_Array** is NCollection_DynamicArray semantics, which the algorithm depends on: `Init(N)` writes a default
  item at index N and keeps everything else stored. The enlarged-zone second pass reuses stale points (degenerate
  flag, part-of-common), triangles (cached bounding box, flags, edges) and grows the boxes from the first pass.
  `PolyArray` keeps the same stored/visible split; `IncrementNbItems` grows by 256.
- **SectionLine** keeps OCCT's trailing default StartPoint (`NbStartPoints = len - 1`), so `Prepend` and the chain
  walk index the same items.
- **GetInterferingTriangles** (BVH pair traversal followed by a sort of the pairs) is replaced by an exact X sweep over
  the same boxes (Bnd_Box with its gap, converted as Bnd2BVH does) and a sort by (i, j). The result is the set of all
  pairs whose boxes are not out, in (i, j) order, so it does not depend on the BVH build. NaN coordinates (where a
  BVH could prune differently) do not reach this point. The triangle boxes are cached on the first call
  (gap = deflection + Precision::Confusion); OCCT returns early when set 1 is empty, so set 2's boxes are not computed;
  the port does the same, which matters for the stale reuse above.
- **MergeCouples** uses an NCollection_Map only for membership: the port uses a HashSet with `retain`, which is
  order-independent too.
- **ComputeDeflection** is IntCurveSurface_ThePolyhedronOfHInter(S, U, V).DeflectionOverEstimation:
  max(1.2 * max ComputeDeflectionWithCenter, 1e-4). Its grid points come from GeomGridEval_Surface (which differs in
  the last bits from Adaptor3d_Surface::Value for B-splines) and the triangle centres from D0, as OCCT does.

## Bit identity

Same operation order everywhere (cross products, the `Point` arithmetic with its `Divide` guard against
`gp::Resolution`, the lambda formulas), and the grid evaluator matches GeomGridEval. All 679,468 compared values are
bit-identical (table below), including the mesh sums after refinement, deflections, couple angles and every start
point field.

## Exceptions vs release OCCT

- `Bnd_Box::Get` on a void box throws Standard_ConstructionError in release OCCT: `Error::Construction`.
- B-spline evaluation errors in the grid evaluator: `Error::Failure` (OCCT would raise from BSplSLib/BSplCLib; never
  seen).
- Release OCCT is built with No_Exception: the null-magnitude check in `gp_Vec::Angle` is compiled out, so the port
  computes the angle as release OCCT does (NaN propagation kept), not as a debug build would throw.
- No case in the goldens throws in OCCT.

## Faithful quirks kept

- `IsDegenerated` samples at `i * dU`, not `u1 + i * dU`.
- `FillArrayOfPnt(SurfID, isShiftFwd, Upars, Vpars, ...)` always fills surface 1's arrays (the shifted
  parameter overload); the point-normal overload is used by Perform and is correct.
- `CalculPtsInterTriEdgeCoplanaires`: for TriSurfID 2, SP2's lambda2 uses Tri1's orientation; the parallel branch
  crosses the UV (PEP1.U with PTP1.V); one branch computes PEP2 as PE2 + Edge * lambda2; SP2 uses alpha1/lambda1; the
  `alpha == 0` block is a separate `if`, not `else if`.
- `TriangleEdgeContact` compares SP1.V2 with SP2.V1 once; for TriSurfID 2 with alpha == 1 it sets lambda2 = alpha.
- In TriangleEdgeContact the `NbPoints12 > 1` branch is unreachable; ported anyway.
- `TriContact`: the couple angle is declared outside the pair loop, so with tiny normals the previous pair's angle is
  kept.
- `StartPointsChain`: `SPNext` persists across loop iterations.
- The debug `printf` in CheckSameSP (`e1 == e2 == -2`) and in TriangleEdgeContact ("Cote PT2PT3 nul1") is dropped (OCCT
  prints to stdout; the oracle sends stdout to /dev/null).

## OCCT UB

ASan run (`oracle/intss_polyh_asan.sh`, all IntPolyh sources and IntCurveSurface_ThePolyhedronOfHInter compiled in
with -fsanitize=address): both oracles clean, output identical to the goldens. No case excluded.

## Private helpers that belong elsewhere

- `grid_eval.rs` is a copy of `crates/occt-extrema2/src/grid_eval.rs` (GeomGridEval_Surface/Curve). occt-intss does
  not depend on occt-extrema2; replace the copy with that module (or move GeomGridEval to a shared crate) when the
  dependency is added. `curve_grid` is unused here.

## Tests and agreement

`crates/occt-intss/tests/intss_polyh.rs` against `goldens/intss_polyh.json` (5.3 MB) and
`goldens/intss_polyh_mail.json` (9.5 MB), from `oracle/intss_polyh.cpp` (`make -C oracle bin/intss_polyh
bin/intss_polyh_mail`). 19 families x 10 pairs (B-spline sheets with several branches, closed loops on bumps,
sphere/plane, cylinder/sheet, torus/plane (two loops), near-tangent and tangent planes on a Bezier bump, sphere and
tangent plane, coincident and overlapping sheets, no intersection, Bezier/Bezier, crossing cylinders, cone/plane,
extrusion and revolution of B-spline curves, rational sheets, sphere/sphere, planes through grid nodes, a plane just
outside a sheet's domain, coincident planes); faces go through BRepTools text, both orders, random grid sizes 3..24.

| test | ops | values compared | bit-identical | worst ulps | OCCT throws agreed |
|---|---|---|---|---|---|
| `intss_polyh_intersection` (both constructors: done, parallel, every line point, tangent zones) | 380 | 228,379 | 100% | 0 | 0 |
| `intss_polyh_maillage` (standard pass + enlarged retry, shifted grids: deflections, mesh state after refinement, couples with angles, every StartPoint field) | 380 | 451,089 | 100% | 0 | 0 |

Integer state (counts, triangle/edge indices, chain lists, flags) must match exactly and does. 1,346 section lines,
about 28,500 line points; 337 of 380 intersections have lines, 18 report parallel, 14 have tangent zones; the
advanced (shifted grid) pass ran 83 times and its result was kept 58 times.

## Not ported

- The `Dump` methods of Point, Edge, Couple, Triangle, StartPoint and SectionLine (printf only).

## Follow-ups

- Swap `grid_eval.rs` for the occt-extrema2 module once occt-intss may depend on it.
- The enlarged-zone retry runs in the goldens (29 times) but never finds couples there; a case where it does would
  cover the stale-box path more strongly.
