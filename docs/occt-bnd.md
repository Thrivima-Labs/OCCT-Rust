# occt-bnd

A port of the OCCT 8.0.2 bounding volumes, and of the code that boxes geometry and shapes with them:

- Bnd (TKMath)
- BndLib, BndLib_Add3dCurve, BndLib_Add2dCurve and BndLib_AddSurface, with the GeomBndLib classes they delegate to in OCCT 8 (TKGeomBase)
- BRepBndLib::Add and AddClose (TKTopAlgo), on shapes read with `occt_topo::brep_tools::read`

Every result is bit-identical to OCCT. That includes the tolerance enlargement, the gap, open directions, and which inputs fail.

## OCCT files → Rust modules

| OCCT | Rust |
|---|---|
| Bnd_Box | `bnd_box.rs` (`BndBox`) |
| Bnd_Box2d | `bnd_box2d.rs` (`BndBox2d`) |
| Bnd_B3d / Bnd_B3f | `bnd_b3.rs` (generic over `real.rs`) |
| Bnd_B2d / Bnd_B2f | `bnd_b2.rs` |
| Bnd_Sphere | `bnd_sphere.rs` |
| Bnd_Range | `bnd_range.rs` |
| BndLib (gp lines, conics, parabolas, hyperbolas, cylinders, cones, spheres, tori, 2D conics) | `bndlib.rs` |
| BndLib_Add3dCurve: GeomBndLib_Curve and its Line, Circle, Ellipse, Hyperbola, Parabola, BezierCurve, BSplineCurve and OffsetCurve classes, plus SplineHelpers (FillBox, ReduceSplineBox) | `geom_bnd_lib.rs` |
| BndLib_Add2dCurve: GeomBndLib_Curve2d (Line through Offset, and OtherCurve2d) | `geom_bnd_lib2d.rs` |
| BndLib_AddSurface: GeomBndLib_Surface with Plane (TreatInfinitePlane), Cylinder, Cone, Sphere and Torus | `geom_bnd_surface.rs` |
| BRepBndLib::Add/AddClose; BRepTools::UVBounds/AddUVBounds; BRepAdaptor_Curve/Surface; Adaptor3d_CurveOnSurface::EvalKPart; GeomBndLib_OtherCurve::Box | `brep_bnd_lib.rs` |
| Standard_Failure / Standard_ConstructionError / Standard_DomainError | `error.rs` (`Error`, `Result`) |

## Tests and agreement

Every test compares against goldens written by `oracle/bnd*.cpp`, which links OCCT 8.0.2. The budget is 0 ulps.

| Test | Golden | Values compared | Bit-identical | Errors agreed |
|---|---|---:|---:|---:|
| bnd_box (Bnd_Box, Bnd_Box2d: every method incl. transforms, IsOut, distances, open/whole/void) | bnd_box.json | 127,524 | 127,524 | 285 |
| bnd_misc (Bnd_B2/B3 d/f, Bnd_Sphere, Bnd_Range) | bnd_misc.json | 231,531 | 231,531 | 1 |
| bnd_lib (BndLib on gp, 14 ops) | bnd_lib.json | 149,366 | 149,366 | 500 |
| bnd_curve (BndLib_Add3dCurve Add / AddOptimal, all Geom curve kinds, trimmed/offset) | bnd_curve.json | 35,960 | 35,960 | 89 |
| bnd_curve2d (BndLib_Add2dCurve Add / AddOptimal) | bnd_curve2d.json | 26,436 | 26,436 | 13 |
| bnd_surf (BndLib_AddSurface Add / AddOptimal on elementary and trimmed surfaces) | bnd_surf.json | 86,160 | 86,160 | 30 |
| bnd_brep (BRepBndLib Add / AddClose on BRepPrimAPI solids, faces, edges, wires, vertices, compounds, moved) | bnd_brep.json | 24,000 | 24,000 | 0 |
| **Total** | | **680,977** | **680,977** | **918** |

Each test is one `#[test]` that walks every case in its golden. `cargo test --release -p occt-bnd` runs 7 test binaries. `cargo clippy -p occt-bnd --all-targets` reports 0 warnings. The crate has no `unsafe`.

The bnd_brep cases carry each shape as `BRepTools::Write` text without triangulation in a `"brep"` field. OCCT reads that text back and boxes the copy it reads, as Rust does, so locations and tolerances match exactly. Faces on the 5 elementary surfaces get their own boxes. So do pcurve-only edges: seam and degenerate edges of BRepPrimAPI solids, and edges whose 3D curve is absent. Those go through the ported Adaptor3d_CurveOnSurface iso-line/iso-circle cases or OtherCurve sampling.

## Benchmarks

Measured with `oracle/bin/bnd_bench` and `cargo run --release -p occt-bnd --example bench`, run from the repository root. Times are ns/op, best of 5. All 8 checksums are identical.

| Operation | OCCT | Rust | Rust is |
|---|---:|---:|---|
| box_add_points (8 Add(gp_Pnt) + Enlarge) | 32.7 | 7.5 | 4.3× faster |
| bndlib_circ_arc | 154.8 | 161.8 | 4% slower |
| bndlib_sphere_patch | 1,296 | 1,165 | 10% faster |
| bndlib_torus_patch | 370 | 268 | 28% faster |
| add3dcurve_bspline (deg 3, 10 spans) | 3,445 | 2,534 | 26% faster |
| addsurface_cyl_patch | 480 | 483 | equal |
| brep_add (16 shapes from bnd_brep.json) | 950 | 806 | 15% faster |
| brep_add_close | 870 | 747 | 14% faster |

## Not ported

- **BoxOptimal for free-form geometry.** That covers 3D Bezier/BSpline/other curves, 2D free-form curves, torus and other surfaces. OCCT optimises it with math_PSO + math_BrentMinimum (2D) or MathOpt Brent+PSO (3D). These calls return `Error::Failure`; the analytic AddOptimal cases are ported and tested.
- **GeomBndLib_Surface for other surface kinds:** Bezier, BSpline, revolution, extrusion, offset and other surfaces. That is the 3D OtherSurface sampling and the poles-based boxes. These calls return `Error::Failure`. As a result, BRepBndLib::Add on faces carried by those surfaces also fails.
- **GeomBndLib_OtherCurve on a GeomAdaptor_Curve.** A GeomAdaptor offset curve fails, except for line and circle bases. Under BRepAdaptor_Curve (the BRepBndLib path), offset curves and pcurve-only edges are sampled by the ported OtherCurve::Box.
- **Adaptor3d_CurveOnSurface on planes with pcurves other than lines and circles.** These fail.
- **BRepBndLib triangulation and polygon paths.** occt-topo carries no triangulation. `use_triangulation` is accepted and ignored, which matches OCCT on shapes without meshes.
- **Other BRepBndLib entry points:** AddOptimal, AddOBB, and Bnd_OBB, which needs PCA over points and triangulations.
- **Bnd_BoundSortBox, Bnd_Tools and the NCollection UBTree fillers.**

## Gaps and follow-ups

- **occt-gprop** has its own copy of BRepTools::UVBounds in `src/bnd2d.rs`. It could switch to `occt_bnd::brep_bnd_lib::uv_bounds` and `geom_bnd_lib2d`.
- **occt-geom.** A shared Adaptor3d_CurveOnSurface, and a BRepAdaptor_Curve/Surface in occt-topo, would let `brep_bnd_lib.rs` drop its private EvalKPart copy.
- **Porting MathOpt / math_PSO in occt-math** would unlock BoxOptimal for free-form curves and surfaces.
- **Free-form surface boxes** (Bezier, BSpline, revolution, extrusion) are the next step towards BRepBndLib on general imported shapes.
