# occt-geom: OCCT 8.0.2 Geom / Geom2d in Rust

Status: every concrete Geom (TKG3d) and Geom2d (TKG2d) class is ported, and every golden value is bit-identical to
OCCT 8.0.2 (0 ulps, budget 0 everywhere): about 2.21 million values in 98,393 cases, with 14,789 OCCT exceptions
reproduced as `Err`. See "Tests and agreement". Evaluation through the `Curve`/`Surface` enums runs at
OCCT's speed or a little faster: the geometric mean over 63 benchmarks is 1.07x OCCT, and 1.12x with LTO.

The public API (the traits and enums below) was committed first so occt-topo could build on it.

## Design: OCCT's handle hierarchy in Rust

OCCT models geometry as a class hierarchy (`Geom_Geometry` > `Geom_Curve` > `Geom_Conic` > `Geom_Circle`, ...)
used through reference-counted handles (`Handle(Geom_Curve)`) with virtual calls for every evaluation. The port uses
**a trait per abstract class plus a closed enum per abstract class**:

- `GeomCurve` (Geom_Curve), `GeomSurface` (Geom_Surface), `geom2d::GeomCurve2d` (Geom2d_Curve): the virtual
  interface, implemented by every concrete type (`Line`, `Circle`, `BSplineCurve`, `Plane`, `BSplineSurface`, ...).
  Code that knows the concrete kind (an algorithm specialised for planes, the benchmarks) calls it with static
  dispatch and full inlining.
- `Curve`, `Surface`, `geom2d::Curve2d`: `enum`s with one variant per concrete OCCT class. They implement the same
  trait by `match`. This is what the topology stores.
- Sharing: `HCurve = Arc<Curve>`, `HSurface = Arc<Surface>`, `HCurve2d = Arc<Curve2d>` stand for
  `Handle(Geom_...)`. Wrappers (`TrimmedCurve`, `OffsetCurve`, `RectangularTrimmedSurface`, `OffsetSurface`,
  `SurfaceOfLinearExtrusion`, `SurfaceOfRevolution`) hold their basis as `Arc<Curve>` / `Arc<Surface>`, so the
  recursive structure (a trimmed offset of a B-spline) needs no trait objects. Mutation is copy-on-write
  (`Arc::make_mut`): OCCT's wrappers copy their basis on construction anyway, and edges/faces share geometry
  read-only (placement goes through TopLoc_Location, not by mutating the curve).

Why not `Arc<dyn GeomCurve>` (open extension like OCCT)?
- Speed: an enum `match` is a predictable jump the compiler can inline into the caller; a `dyn` call is an indirect
  call that blocks inlining of the small elementary evaluators (a line D0 is 3 multiply-adds). Geometry evaluation
  sits in the innermost loops of every algorithm (projection, intersection, meshing), so this matters.
- Exhaustive matching: algorithms in OCCT constantly switch on the type (`GeomAbs_CurveType`, `DynamicType() ==
  STANDARD_TYPE(Geom_Plane)`); an enum turns those down-casts into compile-checked `match` arms.
- OCCT's set of geometry classes is closed in practice (TKG3d/TKG2d); adding a kind means adding a variant, which
  the compiler then flags in every `match`.
- `Send + Sync`: geometry is immutable once shared, with no interior mutability (OCCT 8's Geom_BSplineCurve has no
  cache; caches live in the adaptors), so shapes can be evaluated from many threads.

Cost: the enum is as large as its largest variant (the B-spline variants hold their arrays in `Vec`s, so the enum
stays small: a few hundred bytes at most, and it is normally behind an `Arc` anyway).

Errors: evaluation returns `Result` because some kinds can fail (offset curves/surfaces raise
Geom_UndefinedValue/Derivative, `DN` with a bad order raises Geom_UndefinedDerivative). For the elementary kinds the
`Ok` is free after inlining.

Results: OCCT 8's `ResD1..ResD3` structs become `CurveD1..CurveD3`, `SurfD1..SurfD3`, `Curve2dD1..Curve2dD3`.

## Ported files

| OCCT 8.0.2 | Rust module |
|---|---|
| Geom_Geometry / Geom_Curve (virtual interface, Reversed, Period, transformations) | `curve.rs` (trait `GeomCurve`, enum `Curve`) |
| Geom_Surface (virtual interface, UReversed/VReversed, UPeriod/VPeriod) | `surface.rs` (trait `GeomSurface`, enum `Surface`) |
| Geom_Line | `line.rs` |
| Geom_Conic, Geom_Circle, Geom_Ellipse, Geom_Hyperbola, Geom_Parabola | `conic.rs` |
| Geom_TrimmedCurve, Geom_BoundedCurve | `trimmed_curve.rs` |
| Geom_BezierCurve | `bezier_curve.rs` |
| Geom_BSplineCurve.cxx, Geom_BSplineCurve_1.cxx | `bspline_curve.rs` |
| Geom_OffsetCurve, Geom_OffsetCurveUtils.pxx | `offset_curve.rs` |
| Geom_ElementarySurface, Geom_Plane, Geom_CylindricalSurface, Geom_ConicalSurface, Geom_SphericalSurface, Geom_ToroidalSurface | `elementary.rs` |
| Geom_BezierSurface | `bezier_surface.rs` |
| Geom_BSplineSurface.cxx, _1.cxx (+ BSplSLib::Iso/Reverse and 2D PLib trimming helpers) | `bspline_surface.rs`, `bspline_surface/surf_util.rs` |
| Geom_RectangularTrimmedSurface | `rect_trimmed_surface.rs` |
| Geom_SweptSurface, Geom_SurfaceOfLinearExtrusion, Geom_ExtrusionUtils.pxx | `extrusion.rs` |
| Geom_SurfaceOfRevolution, Geom_RevolutionUtils.pxx | `revolution.rs` |
| Geom_OffsetSurface, Geom_OffsetSurfaceUtils.pxx, CSLib::Normal/DNNUV/DNNormal (private) | `offset_surface.rs`, `offset_surface/{eval,cslib}.rs` |
| Geom2d_Curve | `geom2d/mod.rs` (trait `GeomCurve2d`, enum `Curve2d`) |
| Geom2d_Line | `geom2d/line.rs` |
| Geom2d_Conic, Circle, Ellipse, Hyperbola, Parabola | `geom2d/conic.rs` |
| Geom2d_TrimmedCurve | `geom2d/trimmed.rs` |
| Geom2d_BezierCurve | `geom2d/bezier.rs` |
| Geom2d_BSplineCurve.cxx, _1.cxx | `geom2d/bspline.rs` |
| Geom2d_OffsetCurve, Geom2d_OffsetCurveUtils.pxx | `geom2d/offset.rs` |
| GeomAdaptor_Curve (+ BSplCLib::Intervals, the adaptor's offset evaluation) | `adaptor.rs` (`GeomAdaptorCurve`, `CurveType`) |
| libm `remainder` (Geom_TrimmedCurve IsClosed/IsPeriodic) | `util.rs` (fdlibm port) |

Every kind has the full interface: D0..D3 and DN, bounds, IsClosed/IsPeriodic/Period, Continuity/IsCN, Reverse and
ReversedParameter, Transform with TransformedParameter/ParametricTransformation (TransformParameters for surfaces),
UIso/VIso, and the mirror/rotate/scale/translate moves (defaults on the trait, routed through `Transform` as in
Geom_Geometry). B-spline and Bezier curves and surfaces have their whole modification API (degree elevation, knot
insertion and removal, segment, periodic/origin changes, pole and weight edits, Resolution, LocateU/V, IsG1, local
evaluation).

## How evaluation matches OCCT 8 bit for bit

- OCCT 8.0.2's Geom classes evaluate directly: there is no cache in Geom_BSplineCurve/Surface (the caches live in
  GeomAdaptor). The port calls occt-bspl's BSplCLib/BSplSLib the same way, with the same arguments. For example, a
  B-spline curve's D0..D3 locate the span on the distinct knots with the *unnormalised* parameter (OCCT 8 computes
  PeriodicNormalization and then does not use the result), while DN passes the flat knots with index 0.
- Elementary kinds go through occt-gp's ElCLib/ElSLib, which call glibc `sincos` the way OCCT's binary does
  (`occt_gp::sin_cos`).
- Geom_TrimmedCurve::IsClosed/IsPeriodic use libm `remainder`. `util::remainder` is fdlibm's exact algorithm, so the
  result has the same bits.
- Geom_BSplineCurve::IsG1 compares in `long double` (x87 80-bit). This is emulated exactly with a two-sum
  comparison.
- Wrappers delegate in OCCT's order. TrimmedCurve and RectangularTrimmedSurface do not check the parameter
  against the trim, as in OCCT 8. OffsetSurface stores the equivalent elementary surface (OCCT 8's evaluation
  representation for offsets of elementary surfaces) and evaluates through it. Reverse and Transform drop it, as in
  OCCT.
- The OCCT 8 `EvalRepresentation` hooks (a user-set alternative geometry for B-splines, extrusions, revolutions and
  offsets) are not ported. They are null unless set explicitly; the offset surface's own equivalent-surface use
  is ported.

## Exceptions and the release build

Explicit `throw`s become `Err` with the OCCT exception kind (`Error::Construction`, `UndefinedDerivative`,
`OutOfRange`, ...). The goldens record a throw as `"e":1`, and the tests require Rust to return `Err` on exactly
those cases. Release OCCT compiles out the `*_Raise_if` checks in its .cxx files. Where those guard memory safety or
give NaN/garbage (index ranges, `DN` with N < 1 on some kinds, Bezier index/weight checks, LocalD* with K1 == K2,
Hyperbola eccentricity/parameter with a zero major radius), Rust still returns `Err`. The oracles throw explicitly
in those cases so that both sides agree.

One correction to an assumption the first draft made: Geom_TrimmedCurve::Reverse can throw. The final SetTrim
re-checks the range, and an unclamped B-spline whose end multiplicities differ has a reversed range that is not the
mirror of its range. `TrimmedCurve::try_reverse` returns that error; the infallible `GeomCurve::reverse` leaves the
state OCCT leaves after the exception.

## Tests and agreement

All goldens come from `oracle/geom*.cpp` linked against OCCT 8.0.2 (built `-O2 -ffp-contract=off`). Inputs are
deterministic (splitmix64): random, at knots, at knot ± 1e-12, at bounds, outside the range or wrapped around the
period, at angles where `sincos` differs from `sin`/`cos`, with degenerate radii, degrees 1..25, rational and
non-rational, periodic and unclamped. Each test asserts that every value is within budget (0 ulps for every op) and
that Rust errors exactly where OCCT throws.

| Golden (oracle → test) | Covers | Cases | Values | Bit-identical | Worst | Errors agreed |
|---|---|---:|---:|---:|---:|---:|
| geom_curve (geom_curve.cpp → tests/curve.rs) | Line, conics, Trimmed, Bezier, BSpline: eval D0..D3/DN at 4 params, props, reverse, transform, trimming, BSpline construction checks, 16 BSpline + 8 Bezier modifications | 4,780 | 314,097 | 314,097 | 0 | 515 |
| geom_elem (geom_elem.cpp → tests/elem.rs) | Plane, cylinder, cone, sphere, torus: eval, props, iso, U/V reversal, transform + parametric transformation, DN errors, constructor checks | 6,200 | 331,336 | 331,336 | 0 | 1,088 |
| geom_bsurf (geom_bsurf.cpp → tests/bsurf.rs) | BSpline/Bezier surfaces: construction, D0..D3 at 8 points, DN, props, iso, Resolution, LocateU/V, 21 + 15 modifications | 2,558 | 269,499 | 269,499 | 0 | 367 |
| geom_swept (geom_swept.cpp → tests/swept.rs) | Linear extrusion, revolution (incl. poles on the axis), rectangular trimmed | 9,600 | 261,800 | 261,800 | 0 | 1,900 |
| geom_offset_curve (→ tests/offset_curve.rs) | Offset of conic, Bezier, BSpline, G1/C0, nested, cusp bases | 12,600 | 78,868 | 78,868 | 0 | 1,908 |
| geom_offset_surface (→ tests/offset_surface.rs) | Offset surfaces: equivalent elementary, generic, singular normals (CSLib), apex cases, transformed copies, C0 bases | 10,200 | 93,151 | 93,151 | 0 | 1,186 |
| geom2d (geom2d.cpp → tests/geom2d.rs) | 2D Line, conics, Trimmed | 20,400 | 259,186 | 259,186 | 0 | 3,273 |
| geom2d_bspl (→ tests/geom2d_bspl.rs) | 2D Bezier, BSpline (eval + modifications) | 12,782 | 198,532 | 198,532 | 0 | 1,368 |
| geom2d_offset (→ tests/geom2d_offset.rs) | 2D offset curves | 18,000 | 164,769 | 164,769 | 0 | 3,149 |
| geom_adaptor (geom_adaptor.cpp → tests/adaptor.rs) | GeomAdaptor_Curve: every kind incl. trimmed/offset, loads, cached span evaluation across spans, local evaluation at the trim ends, continuity, intervals, accessors | 1,273 | 238,105 | 238,105 | 0 | 35 |
| **Total** | | **98,393** | **2,209,343** | **2,209,343** | **0** | **14,789** |

Run: `cargo test --release -p occt-geom -- --nocapture` (prints per-op tables). Use a private
`CARGO_TARGET_DIR`: occt-testkit bakes the golden path in at compile time, so a target dir shared with another
checkout reads that checkout's goldens. Regenerate a golden with
`make -C oracle bin/<name> && oracle/bin/<name> > goldens/<name>.json`.

### OCCT undefined behaviour kept out of the goldens

These inputs crash or read out of bounds in release OCCT 8.0.2, so the generators avoid them:

- **Geom_BSplineCurve::Segment:** a tolerance wider than the knot spans indexes out of its arrays (the oracle
  caps the tolerance at 1e-6 of the range).
- **Geom_BSplineCurve modifications on unclamped non-periodic curves:**
  - IncreaseDegree sizes its pole array for clamped ends only and segfaults.
  - The modification goldens therefore use clamped or periodic curves; evaluation goldens still include
    unclamped ones.
- **Unclamped curves with First >= Last:** OCCT accepts them; the generators skip them.
- **Geom_BSplineSurface:**
  - IncreaseDegree and SetU/VPeriodic on unclamped directions.
  - Zero-length segments.
  - Directions with fewer than deg+1 poles.
  - RemoveKnot leaving a periodic direction under deg+1 poles.
  - Parameters past the end of an unclamped direction (OCCT gives NaN on a zero-length span; occt-bspl clamps the
    span instead).
  - Bezier InsertPole past 26 poles.
- **Geom2d_BSplineCurve:**
  - IncreaseDegree and SetNotPeriodic (heap corruption) on some periodic curves.
  - Periodic curves with fewer than Degree+1 poles.
  - LocalD* knot arguments that read past the multiplicities.
  - The 2D oracle runs the risky ops in a forked child.

## Benchmarks

`oracle/geom_bench.cpp` and `examples/bench.rs` build the same objects from the same splitmix64 inputs and time
D0/D1/D2 through the abstract interface: the `Handle(Geom_Curve)` / `Handle(Geom_Surface)` virtual call in C++, the
`Curve` / `Surface` enum in Rust. Each figure is the best of 5 runs × 2 invocations, over 1024 parameters × 100–200
repetitions. All 63 checksums are equal to OCCT's, so the timed code computes the same bits.

Columns:
- **Rust ns:** the workspace release profile (`codegen-units = 4`, no LTO).
- **Rust LTO ns:** built with `CARGO_PROFILE_RELEASE_LTO=fat CARGO_PROFILE_RELEASE_CODEGEN_UNITS=1`.

Ratios above 1 mean Rust is faster. Machine: the development laptop, single thread.

| op | OCCT ns | Rust ns | OCCT/Rust | Rust LTO ns | OCCT/LTO | checksum |
|---|---:|---:|---:|---:|---:|---|
| curve_line_d0 | 4.1 | 2.5 | 1.64 | 2.8 | 1.48 | equal |
| curve_line_d1 | 3.9 | 2.5 | 1.58 | 2.6 | 1.49 | equal |
| curve_line_d2 | 4.1 | 2.5 | 1.63 | 2.6 | 1.56 | equal |
| curve_circle_d0 | 14.1 | 14.0 | 1.01 | 14.3 | 0.99 | equal |
| curve_circle_d1 | 15.1 | 14.5 | 1.04 | 14.9 | 1.01 | equal |
| curve_circle_d2 | 16.2 | 15.7 | 1.03 | 15.9 | 1.01 | equal |
| curve_ellipse_d0 | 14.3 | 14.6 | 0.98 | 14.7 | 0.98 | equal |
| curve_ellipse_d1 | 15.2 | 15.3 | 1.00 | 15.4 | 0.99 | equal |
| curve_ellipse_d2 | 17.7 | 16.3 | 1.09 | 16.3 | 1.08 | equal |
| curve_bezier6_d0 | 64.8 | 60.9 | 1.06 | 62.6 | 1.03 | equal |
| curve_bezier6_d1 | 67.8 | 88.7 | 0.77 | 91.0 | 0.75 | equal |
| curve_bezier6_d2 | 69.8 | 91.5 | 0.76 | 91.8 | 0.76 | equal |
| curve_bspline3_d0 | 58.8 | 49.1 | 1.20 | 55.9 | 1.05 | equal |
| curve_bspline3_d1 | 66.0 | 62.0 | 1.07 | 67.5 | 0.98 | equal |
| curve_bspline3_d2 | 67.6 | 66.7 | 1.01 | 65.1 | 1.04 | equal |
| curve_bspline3_rat_d0 | 63.8 | 56.1 | 1.14 | 57.2 | 1.12 | equal |
| curve_bspline3_rat_d1 | 86.9 | 75.8 | 1.15 | 75.5 | 1.15 | equal |
| curve_bspline3_rat_d2 | 88.4 | 85.8 | 1.03 | 83.1 | 1.06 | equal |
| curve_trimmed_circle_d0 | 14.0 | 13.7 | 1.02 | 13.7 | 1.02 | equal |
| curve_trimmed_circle_d1 | 14.7 | 14.1 | 1.05 | 14.3 | 1.03 | equal |
| curve_trimmed_circle_d2 | 15.6 | 14.9 | 1.04 | 15.1 | 1.03 | equal |
| curve_offset_circle_d0 | 33.1 | 34.2 | 0.97 | 32.8 | 1.01 | equal |
| curve_offset_circle_d1 | 34.3 | 36.1 | 0.95 | 36.7 | 0.93 | equal |
| curve_offset_circle_d2 | 43.0 | 44.3 | 0.97 | 44.8 | 0.96 | equal |
| curve_offset_bspline3_d0 | 79.1 | 79.7 | 0.99 | 81.8 | 0.97 | equal |
| curve_offset_bspline3_d1 | 82.1 | 82.2 | 1.00 | 87.8 | 0.93 | equal |
| curve_offset_bspline3_d2 | 97.2 | 88.3 | 1.10 | 97.2 | 1.00 | equal |
| surf_plane_d0 | 4.3 | 2.6 | 1.63 | 2.6 | 1.64 | equal |
| surf_plane_d1 | 4.8 | 2.6 | 1.81 | 2.7 | 1.77 | equal |
| surf_plane_d2 | 12.2 | 3.5 | 3.52 | 2.9 | 4.21 | equal |
| surf_cylinder_d0 | 14.6 | 14.8 | 0.99 | 14.2 | 1.03 | equal |
| surf_cylinder_d1 | 15.6 | 13.6 | 1.15 | 13.6 | 1.15 | equal |
| surf_cylinder_d2 | 22.7 | 30.7 | 0.74 | 16.4 | 1.38 | equal |
| surf_cone_d0 | 24.3 | 23.7 | 1.02 | 24.0 | 1.01 | equal |
| surf_cone_d1 | 26.2 | 22.6 | 1.16 | 23.4 | 1.12 | equal |
| surf_cone_d2 | 35.1 | 40.8 | 0.86 | 32.2 | 1.09 | equal |
| surf_sphere_d0 | 24.3 | 24.2 | 1.00 | 23.6 | 1.03 | equal |
| surf_sphere_d1 | 26.1 | 23.5 | 1.11 | 23.4 | 1.11 | equal |
| surf_sphere_d2 | 35.4 | 40.9 | 0.87 | 31.2 | 1.13 | equal |
| surf_torus_d0 | 27.5 | 27.0 | 1.02 | 26.1 | 1.06 | equal |
| surf_torus_d1 | 31.9 | 29.1 | 1.10 | 29.1 | 1.09 | equal |
| surf_torus_d2 | 42.5 | 46.2 | 0.92 | 36.3 | 1.17 | equal |
| surf_bspline_surf3_d0 | 122.2 | 111.0 | 1.10 | 107.5 | 1.14 | equal |
| surf_bspline_surf3_d1 | 159.5 | 162.5 | 0.98 | 157.1 | 1.02 | equal |
| surf_bspline_surf3_d2 | 196.8 | 194.8 | 1.01 | 187.0 | 1.05 | equal |
| surf_bspline_surf3_rat_d0 | 138.7 | 128.0 | 1.08 | 123.2 | 1.13 | equal |
| surf_bspline_surf3_rat_d1 | 235.1 | 257.8 | 0.91 | 231.5 | 1.02 | equal |
| surf_bspline_surf3_rat_d2 | 342.2 | 376.7 | 0.91 | 339.2 | 1.01 | equal |
| surf_extrusion_bspline_d0 | 63.4 | 55.4 | 1.15 | 54.9 | 1.15 | equal |
| surf_extrusion_bspline_d1 | 75.8 | 68.8 | 1.10 | 68.0 | 1.11 | equal |
| surf_extrusion_bspline_d2 | 90.6 | 77.3 | 1.17 | 74.7 | 1.21 | equal |
| surf_revolution_bspline_d0 | 89.2 | 82.9 | 1.08 | 71.8 | 1.24 | equal |
| surf_revolution_bspline_d1 | 115.7 | 113.5 | 1.02 | 90.3 | 1.28 | equal |
| surf_revolution_bspline_d2 | 133.4 | 137.5 | 0.97 | 102.6 | 1.30 | equal |
| surf_rect_trimmed_sphere_d0 | 23.1 | 23.3 | 0.99 | 21.2 | 1.09 | equal |
| surf_rect_trimmed_sphere_d1 | 24.9 | 21.7 | 1.15 | 21.3 | 1.17 | equal |
| surf_rect_trimmed_sphere_d2 | 34.2 | 40.5 | 0.85 | 28.6 | 1.20 | equal |
| surf_offset_sphere_d0 | 27.0 | 31.8 | 0.85 | 25.6 | 1.05 | equal |
| surf_offset_sphere_d1 | 39.6 | 31.4 | 1.26 | 29.4 | 1.35 | equal |
| surf_offset_sphere_d2 | 59.1 | 43.5 | 1.36 | 41.6 | 1.42 | equal |
| surf_offset_bspline_surf3_d0 | 198.2 | 208.6 | 0.95 | 199.6 | 0.99 | equal |
| surf_offset_bspline_surf3_d1 | 254.0 | 244.2 | 1.04 | 238.0 | 1.07 | equal |
| surf_offset_bspline_surf3_d2 | 2395.9 | 2855.4 | 0.84 | 2664.1 | 0.90 | equal |

geomean OCCT/Rust 1.074, OCCT/Rust-LTO 1.124, ops 63

Reading the table:
- **Line, plane, and the other kinds with no transcendental function:** Rust is 1.5–4x faster. Enum dispatch
  inlines the evaluator, while OCCT makes a virtual call and copies its result structs.
- **Kinds that call `sincos`, and the B-spline kinds:** at parity. The time is spent in libm or in occt-bspl's
  BSplCLib/BSplSLib, which are bit-for-bit ports of the same code.
- **Slower without LTO:**
  - Cylinder/cone/sphere/torus D2 (0.74–0.92). occt-gp's `elslib::*_d2`/`*_d3` have no `#[inline]` (the `_d0`/`_d1`
    do), so they are not inlined across crates. With LTO they are 1.1–1.4x faster than OCCT. Fix belongs to occt-gp:
    add `#[inline]`.
  - Rational B-spline surface D1/D2 (0.91): at parity with LTO.
- **Slower with or without LTO:**
  - Bezier curve D1/D2 (0.76): occt-bspl `bezier_d1`/`d2` at degree 5. Geom calls them exactly as OCCT does, so the
    gap is in occt-bspl.
  - Offset B-spline surface D2 (0.84–0.90): `offset_surface/eval.rs` allocates its derivative tables
    (`VecArray2`) on the heap per call, where OCCT uses stack arrays.

## GeomAdaptor_Curve

`adaptor.rs` ports GeomAdaptor_Curve with OCCT 8's evaluation paths:
- lines and conics through ElCLib on the gp value;
- Bezier curves through a one-span BSplCLib_Cache;
- B-spline curves through a span cache that is rebuilt when the parameter leaves the span, with local evaluation
  at exactly First/Last;
- offset curves through an adaptor of the basis.

It also ports Continuity, NbIntervals/Intervals (BSplCLib::Intervals), Trim, Resolution and the accessors.

The cache sits in a `RefCell`, so evaluation stays `&self` as in OCCT. The adaptor is `Send` but not `Sync`, which
matches OCCT's contract that an adaptor is a per-thread object. `Clone` is ShallowCopy: the geometry is shared and
the caches start empty.

## Not ported

- **OCCT 8 `EvalRepresentation` hooks:** Geom_BSplineCurve/Surface, Bezier, extrusion, revolution, offset
  curve/surface `SetEvalRepresentation`. They are null by default; nothing in TKG3d sets them.
- **`MovePoint` / `MovePointAndTangent`:** Geom_BSplineCurve, Geom2d_BSplineCurve and Geom_BSplineSurface. occt-bspl
  has no BSplCLib::MovePoint* yet.
- **Geom_OffsetSurface:**
  - The Geom_OsculatingSurface branch: only its detection of a B-spline/Bezier basis with a degenerate boundary is
    ported; evaluating such a surface at a singular point returns `Error::NotImplemented`.
  - The AdvApprox approximation of UIso/VIso when there is no equivalent surface and the basis is not an extrusion.
    These return `Error::NotImplemented`.
- **Adaptors not ported:** GeomAdaptor_SurfaceOfLinearExtrusion/Revolution, GeomAdaptor_TransformedCurve/Surface
  (Geom2dAdaptor_Curve and GeomAdaptor_Surface are ported, see "Follow-ups" below).
- **Others:** `DumpJson`, `Copy` (Clone covers it), Geom_Transformation/Geom_Point/Geom_Vector/Geom_Direction/
  Geom_Axis* (thin handle wrappers over gp; occt-gp's value types are used directly).

## Gaps and follow-ups

- **Not covered by goldens:**
  - BSpline-surface Local* evaluators.
  - SetU/VKnots.
  - The range versions of Increase/IncrementMultiplicity.
  - SetPoleCol/Row and SetWeightRow/Col.
  - BSpline-curve `insert_knots` with several knots, `increment_multiplicity`, `set_knot_mult`.
- **Private helpers that belong in occt-bspl:**
  - BSplSLib::Iso and BSplSLib::Reverse on grids.
  - The 2D PLib UTrimming/VTrimming/CoefficientsPoles.
  - The static `Rational` test.
- **Performance:** see the three items under Benchmarks.
- **For occt-topo:** every kind its reader still refuses now exists here: 2D Bezier, B-spline, offset and parabola
  curves, and rectangular-trimmed and offset surfaces. Wiring them in is occt-topo's change. `BRep_Tool::CurveOnPlane`
  needs GeomProjLib::ProjectOnPlane + ProjLib_ProjectedCurve, which belong to a later crate (TKGeomAlgo), not to
  Geom.
- **Next adaptors:** Geom2dAdaptor_Curve (BRepAdaptor_Curve2d needs it; it mirrors `adaptor.rs`), then
  GeomAdaptor_Surface.

## Follow-ups (from the occt-extrema work)

Two adaptors were added for occt-extrema's ProjLib and Extrema_ExtPS (both written with their own oracles; every
value bit-identical, budget 0):

| module | OCCT | golden (oracle) | cases | values | result |
|---|---|---|---:|---:|---|
| `adaptor_surface.rs` | GeomAdaptor_Surface | `adaptor_surf.json` (`adaptor_surf.cpp`) | 1644 | 595,998 | all bit-identical, 62 OCCT exceptions agreed |
| `adaptor2d.rs` | Geom2dAdaptor_Curve + Geom2dAdaptor::MakeCurve | `adaptor2d.json` (`adaptor2d.cpp`) | 1515 | 259,692 | all bit-identical, 50 OCCT exceptions agreed |

- **GeomAdaptor_Surface** (`GeomAdaptorSurface`, `SurfaceType`): Load with bounds and tolerances (a trimmed surface
  is replaced by its basis); continuity, intervals (iso-curve adaptor for B-splines, basis-curve adaptor for swept
  surfaces, basis adaptor for offsets), UTrim/VTrim, closure, periods, resolutions, the gp accessors, B-spline/Bezier
  data, swept/offset accessors, and D0–D3/DN on each kind's OCCT path (ElSLib; a one-patch cache for Bezier; the
  patch cache with local evaluation near bounds and knots for B-splines; the swept and offset utilities on
  adaptors). In 8.0.2 Geom_OffsetSurface always stores its equivalent surface as its evaluation representation, so
  the adaptor evaluates the Geom offset surface and never builds OCCT's "equivalent adaptor"; the port does the same.
  OCCT's LocalContinuity reads past the multiplicities when the first bound is at the last knot of a non-periodic
  direction (UB): the port returns CN there and the goldens avoid it.
- **Geom2dAdaptor_Curve** (`Geom2dAdaptorCurve`, `adaptor2d::make_curve`): everything in Geom2dAdaptor_Curve.cxx,
  with the 3D adaptor's evaluation scheme (span cache, local evaluation at First/Last, offset curves through a basis
  adaptor including AdjustDerivative and OCCT 8's aliased `DN(u, 3)`). `bezier()` / `bspline()` return `Option`
  (OCCT returns a null handle). DN with N < 0 at exactly First/Last of a B-spline is UB in OCCT; the port returns
  `Err`.
- **Small changes in existing modules:**
  - `geom2d/bezier.rs`: `weights_opt` is now `pub`, new `poles_xy`.
  - `geom2d/bspline.rs`: new `poles_xy`.
  - `geom2d/offset.rs`: `calc_d0..calc_d3` are `pub(crate)`.
  - `adaptor.rs`: `bspl_intervals` is `pub(crate)`.
  - `offset_surface.rs` / `offset_surface/eval.rs`: `mod eval` is `pub(crate)`, and the offset evaluation takes its
    basis through `pub(crate) trait OffsetBasis`, implemented for `Arc<Surface>` and `GeomAdaptorSurface`.
- **Not ported in the adaptors:** the evaluation-representation shortcuts other than the offset surface's (null
  unless a caller sets one), and the private IfUVBound/Span helpers OCCT 8 no longer calls.
